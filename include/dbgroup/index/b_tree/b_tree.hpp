/*
 * Copyright 2023 Database Group, Nagoya University
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#ifndef B_TREE_DBGROUP_INDEX_B_TREE_B_TREE_HPP_
#define B_TREE_DBGROUP_INDEX_B_TREE_B_TREE_HPP_

// C++ standard libraries
#include <algorithm>
#include <atomic>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <new>
#include <optional>
#include <stdexcept>
#include <thread>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// our libraries
#include <dbgroup/constants.hpp>
#include <dbgroup/index/bulkload.hpp>
#include <dbgroup/index/fix_len_wrapper.hpp>
#include <dbgroup/index/utility.hpp>
#include <dbgroup/lock/omcs_lock.hpp>
#include <dbgroup/lock/utility.hpp>
#include <dbgroup/memory/epoch_based_gc.hpp>

// local sources
#include "dbgroup/index/b_tree/component/common.hpp"
#include "dbgroup/index/b_tree/component/inner_node.hpp"
#include "dbgroup/index/b_tree/component/leaf_node.hpp"
#include "dbgroup/index/b_tree/component/node_header.hpp"
#include "dbgroup/index/b_tree/component/pseudo_guards.hpp"
#include "dbgroup/index/b_tree/component/traversal.hpp"
#include "dbgroup/index/b_tree/iterator.hpp"
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index::b_tree
{
/**
 * @brief A class for representing B+trees based on single-level SMOs.
 *
 * This class provides the standard APIs, which accept both fixed-length and
 * variable-length payloads and output payloads via `PayloadBuf`. See
 * `BTreeFixLen` for fixed-length payloads with APIs returning `std::optional`.
 *
 * @tparam Key A class of stored keys.
 * @tparam Payload A class of stored payloads.
 * @tparam Comp A comparator class for keys.
 * @tparam GC A garbage collector for reusing node pages.
 * @tparam Lock A class for locking each node.
 * @tparam Delta A class for representing delta updates.
 */
template <class Key,
          class Payload,
          class Comp = std::less<Key>,
          class GC = ::dbgroup::memory::EpochBasedGC<>,
          ::dbgroup::lock::OptimisticallyLockable Lock = ::dbgroup::lock::OMCSLock,
          class Delta = Payload>
class BTree
{
  /*##########################################################################*
   * Internal types
   *##########################################################################*/

  using KeyWOPtr = std::remove_pointer_t<Key>;

  // use X locks in place of SIX locks for comparing lock protocols
  using SIXGuard = component::PseudoSIXGuard<Lock>;
  using XGuard = component::PseudoXGuard<Lock>;

  using NodeHeader = component::NodeHeader<Key, Comp, Lock>;
  using InnerNode = component::InnerNode<Key, Comp, Lock>;
  using LeafNode = component::LeafNode<Key, Comp, Lock>;

  template <class Entry>
  using BulkIter = typename std::vector<Entry>::const_iterator;
  using NodeEntry = std::tuple<Key, NodeHeader*, size_t>;
  struct BulkNodes;
  using BulkResult = std::tuple<uint32_t, std::vector<NodeEntry>, BulkNodes>;

 public:
  /*##########################################################################*
   * Public type declarations
   *##########################################################################*/

  /// @brief A class of keys.
  using KeyType = Key;

  /// @brief A class of payloads.
  using PayloadType = Payload;

  /// @brief A buffer for receiving payloads from this index.
  using PayloadBuf = ::dbgroup::index::PayloadBuf<Payload, kMaxVarPaySize>;

  /**
   * @brief A class for iterating through scan results.
   *
   * @tparam kForward A flag for indicating forward or backward order.
   * @note See `::dbgroup::index::b_tree::Iterator` for details.
   */
  template <bool kForward = true>
  using Iterator = ::dbgroup::index::b_tree::Iterator<Key, Payload, Comp, Lock, kForward>;

  /**
   * @brief A class for constructing B+trees with given parameters.
   *
   * If a garbage collector is given, the built B+tree shares it, and so the
   * parameters of garbage collection are ignored.
   *
   * @tparam T A class to be constructed (this class or a class whose
   * constructors receive the same arguments, such as `BTreeFixLen`).
   */
  template <class T>
  class BuilderFor;

  /// @brief A class for constructing B+trees with given parameters.
  using Builder = BuilderFor<BTree>;

  /*##########################################################################*
   * Public constructors and assignment operators
   *##########################################################################*/

  /**
   * @brief Construct a new tree.
   *
   * @param page_size The page size for each node (default: `kDefaultPageSize`).
   * @param gc_interval_ms The interval of garbage collection in milliseconds
   * (default: `kDefaultGCTime`).
   * @param gc_thread_num The number of worker threads for garbage collection
   * (default: `kDefaultGCThreadNum`).
   * @param min_node_size The size threshold for invoking a merge-operation
   * (default: `page_size / 8` or `max_merged_size` if smaller).
   * @param max_merged_size The maximum size of merged nodes (default:
   * `page_size / 2`).
   * @param scan_fallback The number of retries for copying each leaf node before
   * scans fall back to shared locks (default: `64Ki / page_size`).
   * @throws std::invalid_argument if the page size, the maximum size of merged
   * nodes, or the size threshold for invoking a merge-operation is invalid.
   */
  explicit BTree(  //
      const size_t page_size = kDefaultPageSize,
      const size_t gc_interval_ms = kDefaultGCTime,
      const size_t gc_thread_num = kDefaultGCThreadNum,
      const std::optional<size_t> min_node_size = std::nullopt,
      const std::optional<size_t> max_merged_size = std::nullopt,
      const std::optional<size_t> scan_fallback = std::nullopt)
      : page_size_{VerifyPageSize(page_size)}
      , max_merged_size_{VerifyMaxMergedSize(max_merged_size, page_size_)}
      , min_node_size_{VerifyMinNodeSize(min_node_size, page_size_, max_merged_size_)}
      , scan_fallback_{scan_fallback.value_or(kDefaultScanRetrySize / page_size_)}
      , gc_{std::make_shared<GC>(gc_interval_ms, gc_thread_num)}
  {
  }

  /**
   * @brief Construct a new tree.
   *
   * @param gc A garbage collector shared with other indexes for reusing
   * internal pages.
   * @param page_size The page size for each node (default: `kDefaultPageSize`).
   * @param min_node_size The size threshold for invoking a merge-operation
   * (default: `page_size / 8` or `max_merged_size` if smaller).
   * @param max_merged_size The maximum size of merged nodes (default:
   * `page_size / 2`).
   * @param scan_fallback The number of retries for copying each leaf node before
   * scans fall back to shared locks (default: `64Ki / page_size`).
   * @throws std::invalid_argument if the garbage collector is `nullptr`, or
   * the page size, the maximum size of merged nodes, or the size threshold for
   * invoking a merge-operation is invalid.
   */
  explicit BTree(  //
      std::shared_ptr<GC> gc,
      const size_t page_size = kDefaultPageSize,
      const std::optional<size_t> min_node_size = std::nullopt,
      const std::optional<size_t> max_merged_size = std::nullopt,
      const std::optional<size_t> scan_fallback = std::nullopt)
      : page_size_{VerifyPageSize(page_size)}
      , max_merged_size_{VerifyMaxMergedSize(max_merged_size, page_size_)}
      , min_node_size_{VerifyMinNodeSize(min_node_size, page_size_, max_merged_size_)}
      , scan_fallback_{scan_fallback.value_or(kDefaultScanRetrySize / page_size_)}
      , gc_{VerifyGC(std::move(gc))}
  {
  }

  BTree(const BTree&) = delete;
  BTree(BTree&&) = delete;

  auto operator=(const BTree&) -> BTree& = delete;
  auto operator=(BTree&&) -> BTree& = delete;

  /*##########################################################################*
   * Public destructors
   *##########################################################################*/

  /**
   * @brief Destroy the object.
   *
   */
  ~BTree()
  {
    TraverseAllNodes([&](NodeHeader* const node) { FreePage(node); });
  }

  /*##########################################################################*
   * Public read APIs
   *##########################################################################*/

  /**
   * @brief Read the payload corresponding to a given key if it exists.
   *
   * @param[in] key A search key.
   * @param[in] key_len The length of a target key.
   * @param[out] out A buffer for storing a read payload (ignored if nullptr).
   * @retval true if the key exists.
   * @retval false otherwise.
   * @throws std::invalid_argument if the key length is invalid.
   * @note If this function returns false, the contents of `out` are
   * unspecified.
   */
  auto
  Read(  //
      const Key& key,
      const size_t key_len,
      PayloadBuf* const out)  //
      -> bool
  {
    VerifyKeyLength<Key, kMaxVarKeySize>(key_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      const auto [found, deleted, pos] = node->CheckUniqueness(key, key_len);
      const auto exist = found && !deleted;
      if (exist) {
        node->CopyOldPayload(pos, out);
      }
      if (grd.VerifyVersion(kNoMask)) return exist;
      stack.emplace_back(node);
    }
  }

  /**
   * @brief Perform a range scan in forward order with given keys.
   *
   * @param begin_key A pair of a begin key and its openness (true=closed).
   * @param end_key A pair of an end key and its openness (true=closed).
   * @return An iterator for accessing the records in forward order.
   * @throws std::invalid_argument if the length of a given key is invalid.
   * @note The iterator holds a guard for GC, so it must be destroyed before
   * this index (long-lived iterators delay the release of garbage). Since GC
   * guards cannot be nested, a thread holding the iterator must not call the
   * other APIs.
   * @note If keys have variable-length data, the iterator copies the key to
   * finish scanning, so callers can release the given keys after this function
   * returns.
   */
  [[nodiscard]]
  auto
  Scan(  //
      const ScanKey<Key>& begin_key = std::nullopt,
      const ScanKey<Key>& end_key = std::nullopt)  //
      -> Iterator<true>
  {
    VerifyScanKeys<Key, kMaxVarKeySize>(begin_key, end_key);
    auto gc_grd = gc_->CreateEpochGuard();
    return Iterator<true>{begin_key,   end_key,           &root_,
                          AllocPage(), std::move(gc_grd), scan_fallback_};
  }

  /**
   * @brief Perform a range scan in backward order with given keys.
   *
   * @param begin_key A pair of a begin key and its openness (true=closed).
   * @param end_key A pair of an end key and its openness (true=closed).
   * @return An iterator for accessing the records in backward order.
   * @throws std::invalid_argument if the length of a given key is invalid.
   * @note The iterator holds a guard for GC, so it must be destroyed before
   * this index (long-lived iterators delay the release of garbage). Since GC
   * guards cannot be nested, a thread holding the iterator must not call the
   * other APIs.
   * @note If keys have variable-length data, the iterator copies the key to
   * finish scanning, so callers can release the given keys after this function
   * returns.
   */
  [[nodiscard]]
  auto
  ScanBackward(  //
      const ScanKey<Key>& begin_key = std::nullopt,
      const ScanKey<Key>& end_key = std::nullopt)  //
      -> Iterator<false>
  {
    VerifyScanKeys<Key, kMaxVarKeySize>(begin_key, end_key);
    auto gc_grd = gc_->CreateEpochGuard();
    return Iterator<false>{begin_key,   end_key,           &root_,
                           AllocPage(), std::move(gc_grd), scan_fallback_};
  }

  /*##########################################################################*
   * Public write APIs
   *##########################################################################*/

  /**
   * @brief Write (i.e., put) a given key/payload pair.
   *
   * @param key A target key.
   * @param key_len The length of a target key.
   * @param payload A target payload.
   * @param pay_len The length of a target payload.
   * @param merger A function for merging payloads.
   * @throws std::invalid_argument if the key or payload length is invalid.
   * @note This function is the alias of `Upsert`.
   */
  void
  Write(  //
      const Key& key,
      const size_t key_len,
      const Payload& payload,
      const size_t pay_len,
      Merger<Payload, Payload> merger = nullptr)
  {
    Upsert(key, key_len, payload, pay_len, nullptr, merger);
  }

  /**
   * @brief Upsert (update or insert) a given key/payload pair.
   *
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload.
   * @param[in] pay_len The length of a target payload.
   * @param[out] old A buffer for storing a previous payload (ignored if nullptr).
   * @param[in] merger A function for merging payloads.
   * @retval true if an existing record is updated.
   * @retval false if a new record is inserted.
   * @throws std::invalid_argument if the key or payload length is invalid.
   * @note `merger` may be called multiple times due to retries, so it must not
   * have side effects.
   */
  auto
  Upsert(  //
      const Key& key,
      const size_t key_len,
      const Payload& payload,
      const size_t pay_len,
      PayloadBuf* const old = nullptr,
      Merger<Payload, Payload> merger = nullptr)  //
      -> bool
  {
    VerifyKeyLength<Key, kMaxVarKeySize>(key_len);
    VerifyPayloadLength<Payload, kMaxVarPaySize>(pay_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key, key_len);
      if (auto six_grd = SIXGuard{grd.TryLockX(kSMOMask)}; six_grd) {
        if (VerNE<kInsDelMask>(grd, six_grd)) {
          deleted = node->LinearSearch(key, pos, found);
        }
        if (found && !deleted) {
          node->template Update<Payload, Payload>(  //
              pos, key, key_len, payload, pay_len, old, merger, six_grd);
          if (!six_grd) return true;
        } else {
          node->Insert(pos, found, key, key_len, GetSrcAddr(payload), pay_len, six_grd);
          if (!six_grd) return false;
        }
        Split(stack, node, std::move(six_grd));
      }
      stack.emplace_back(node);
    }
  }

  /**
   * @brief Insert a given key/payload pair.
   *
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload.
   * @param[in] pay_len The length of a target payload.
   * @param[out] old A buffer for storing an existing payload (ignored if nullptr).
   * @retval true if a new record is inserted.
   * @retval false if the key exists.
   * @throws std::invalid_argument if the key or payload length is invalid.
   */
  auto
  Insert(  //
      const Key& key,
      const size_t key_len,
      const Payload& payload,
      const size_t pay_len,
      PayloadBuf* const old = nullptr)  //
      -> bool
  {
    VerifyKeyLength<Key, kMaxVarKeySize>(key_len);
    VerifyPayloadLength<Payload, kMaxVarPaySize>(pay_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key, key_len);
      if (found && !deleted) {
        node->CopyOldPayload(pos, old);
        if (grd.VerifyVersion(kNoMask)) return false;
      } else if (auto six_grd = SIXGuard{grd.TryLockX(kSMOMask)}; six_grd) {
        if (VerNE<kInsDelMask>(grd, six_grd)) {
          deleted = node->LinearSearch(key, pos, found);
          if (found && !deleted) {
            node->CopyOldPayload(pos, old);
            return false;
          }
        }
        node->Insert(pos, found, key, key_len, GetSrcAddr(payload), pay_len, six_grd);
        if (!six_grd) return true;
        Split(stack, node, std::move(six_grd));
      }
      stack.emplace_back(node);
    }
  }

  /**
   * @brief Update a record using a given key/payload pair.
   *
   * @tparam T A delta-payload class (`Payload` or `Delta`).
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload or delta.
   * @param[in] pay_len The length of a target payload or delta.
   * @param[out] old A buffer for storing a previous payload (ignored if nullptr).
   * @param[in] merger A function for merging payloads.
   * @retval true if the key exists (i.e., succeeded).
   * @retval false otherwise.
   * @throws std::invalid_argument if the key or payload length is invalid.
   * @note A delta (i.e., `T` is not `Payload`) requires `merger`. `merger` may
   * be called multiple times due to retries, so it must not have side effects.
   */
  template <class T = Payload>
  auto
  Update(  //
      const Key& key,
      const size_t key_len,
      const std::type_identity_t<T>& payload,
      const size_t pay_len,
      PayloadBuf* const old = nullptr,
      Merger<Payload, T> merger = nullptr)  //
      -> bool
  {
    static_assert(                                               //
        std::is_same_v<T, Payload> || std::is_same_v<T, Delta>,  //
        "The update API requires the pre-defined Payload or Delta types.");
    VerifyKeyLength<Key, kMaxVarKeySize>(key_len);
    VerifyPayloadLength<T, kMaxVarPaySize>(pay_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key, key_len);
      if (!found || deleted) {
        if (grd.VerifyVersion(kInsDelMask)) return false;
      } else if (auto six_grd = SIXGuard{grd.TryLockX(kSMOMask)}; six_grd) {
        if (VerNE<kInsDelMask>(grd, six_grd)) {
          deleted = node->LinearSearch(key, pos, found);
          if (!found || deleted) return false;
        }
        node->template Update<Payload, T>(  //
            pos, key, key_len, payload, pay_len, old, merger, six_grd);
        if (!six_grd) return true;
        Split(stack, node, std::move(six_grd));
      }
      stack.emplace_back(node);
    }
  }

  /**
   * @brief Delete a record using a given key.
   *
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[out] old A buffer for storing a deleted payload (ignored if nullptr).
   * @retval true if the key exists (i.e., succeeded).
   * @retval false otherwise.
   * @throws std::invalid_argument if the key length is invalid.
   */
  auto
  Delete(  //
      const Key& key,
      const size_t key_len,
      PayloadBuf* const old = nullptr)  //
      -> bool
  {
    VerifyKeyLength<Key, kMaxVarKeySize>(key_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key, key_len);
      if (!found || deleted) {
        if (grd.VerifyVersion(kInsDelMask)) return false;
      } else if (auto six_grd = SIXGuard{grd.TryLockX(kSMOMask)}; six_grd) {
        if (VerNE<kInsDelMask>(grd, six_grd)) {
          deleted = node->LinearSearch(key, pos, found);
          if (!found || deleted) return false;
        }
        node->CopyOldPayload(pos, old);
        node->Delete(pos, min_node_size_, six_grd);
        if (six_grd) {
          TryMerge(stack, node, std::move(six_grd));
        }
        return true;
      }
      stack.emplace_back(node);
    }
  }

  /*##########################################################################*
   * Public utilities
   *##########################################################################*/

  /**
   * @brief Bulkload specified key/payload pairs.
   *
   * This function loads the given entries into this index. Keys in the entries
   * must be unique and sorted in ascending order. This function uses only the
   * threads needed to assign at most `entries_per_thread` entries to each
   * thread.
   *
   * @tparam Entry A container of a key/payload pair.
   * @param entries All entries for bulkload.
   * @param thread_num The maximum number of threads used for bulkload.
   * @param leaf_fill The ratio of records to the capacity of leaf nodes.
   * @param inner_fill The ratio of records to the capacity of inner nodes.
   * @param entries_per_thread The maximum number of entries assigned to each
   * thread.
   * @throws std::invalid_argument if the fill factors are invalid,
   * `entries_per_thread` is zero, or the entries have invalid key/payload
   * lengths or are not sorted without duplicates.
   * @throws std::logic_error if this index is not empty.
   * @note This function must not be called concurrently with other APIs. For
   * variable-length payloads, each entry must be a tuple of a key, a payload,
   * the length of the key, and the length of the payload. If an exception is
   * thrown, this index remains empty and the nodes constructed so far are
   * released.
   * @note The capacity of nodes excludes the space for a header and a highest
   * key, and each node has at least two records regardless of the fill
   * factors.
   */
  template <class Entry>
  void
  Bulkload(  //
      const std::vector<Entry>& entries,
      const size_t thread_num = 1,
      const double leaf_fill = kDefaultLeafFillFactor,
      const double inner_fill = kDefaultInnerFillFactor,
      const size_t entries_per_thread = bulkload::kDefaultEntriesPerThread)
  {
    static_assert(  //
        !IsVarLenData<Payload>() || std::tuple_size_v<Entry> == 4,
        "Bulkload entries for variable-length payloads must include their lengths.");
    VerifyFillFactor(leaf_fill);
    VerifyFillFactor(inner_fill);
    bulkload::VerifyEntriesPerThread(entries_per_thread);
    if (entries.empty()) return;
    VerifyEmptiness();

    // construct nodes owned by `owner` until they are linked to this tree
    const auto rec_num = entries.size();
    const auto th_num = bulkload::GetThreadNum(rec_num, thread_num, entries_per_thread);
    auto [level, nodes, owner] =
        (th_num <= 1)
            ? BulkloadWithSingleThread<Entry>(entries.cbegin(), rec_num, leaf_fill, inner_fill)
            : BulkloadWithMultiThreads<Entry>(entries, th_num, leaf_fill, inner_fill);

    // create upper layers until a root node is created
    while (nodes.size() > 1) {
      nodes = ConstructSingleLevel<NodeEntry>(  //
          nodes.cbegin(), nodes.size(), level++, inner_fill, owner);
    }
    owner.nodes.clear();  // the constructed nodes are linked to this tree below
    auto* const new_root = std::get<1>(nodes.front());
    NodeHeader::RemoveLeftmostKeys(new_root);

    // set a new root and release the old one
    auto* const old_root = root_.exchange(new_root, kRelease);
    gc_->AddGarbage(old_root, page_size_);
  }

  /**
   * @retval 1st: The actual usage of this index.
   * @retval 2nd: The allocated memory amount for this index.
   * @note This function is not thread-safe. Call it only when no other
   * threads access this index.
   */
  [[nodiscard]]
  auto
  MemoryUsage() const  //
      -> std::pair<size_t, size_t>
  {
    size_t total_used{};
    size_t total_alloc{};
    const auto usage = MemoryUsageDetailed();
    for (const auto& [used, allocated] : usage) {
      total_used += used;
      total_alloc += allocated;
    }
    return {total_used, total_alloc};
  }

  /**
   * @return The memory usage of each level.
   * @retval 1st: The actual usage of this index.
   * @retval 2nd: The allocated memory amount for this index.
   * @note This function is not thread-safe. Call it only when no other
   * threads access this index.
   */
  [[nodiscard]]
  auto
  MemoryUsageDetailed() const  //
      -> std::vector<std::pair<size_t, size_t>>
  {
    std::vector<std::pair<size_t, size_t>> usage{};
    usage.reserve(kInitialHeight);
    TraverseAllNodes([&](NodeHeader* const node) {
      const auto level = node->Level();
      while (usage.size() <= level) [[unlikely]] {
        usage.emplace_back();
      }
      auto& [used, allocated] = usage[level];
      used += node->Usage();
      allocated += page_size_;
    });

    return usage;
  }

  /*##########################################################################*
   * Public type definitions
   *##########################################################################*/

  template <class T>
  class BuilderFor
  {
   public:
    /*########################################################################*
     * Public constructors and assignment operators
     *########################################################################*/

    BuilderFor() = default;

    BuilderFor(const BuilderFor&) = default;
    BuilderFor(BuilderFor&&) noexcept = default;

    auto operator=(const BuilderFor&) -> BuilderFor& = default;
    auto operator=(BuilderFor&&) noexcept -> BuilderFor& = default;

    /*########################################################################*
     * Public destructors
     *########################################################################*/

    ~BuilderFor() = default;

    /*########################################################################*
     * Public utilities
     *########################################################################*/

    /**
     * @brief Construct a B+tree with the set parameters.
     *
     * @return A constructed B+tree.
     * @throws std::invalid_argument if the set parameters are invalid.
     * @note If a garbage collector is set, the B+tree uses it instead of
     * creating a new one with the set parameters.
     */
    [[nodiscard]]
    auto
    Build() const  //
        -> std::unique_ptr<T>
    {
      if (gc_) {
        return std::make_unique<T>(gc_, page_size_, min_node_size_, max_merged_size_,
                                   scan_fallback_);
      }
      return std::make_unique<T>(  //
          page_size_, gc_interval_, gc_thread_num_, min_node_size_, max_merged_size_,
          scan_fallback_);
    }

    /*########################################################################*
     * Public setters
     *########################################################################*/

    /**
     * @param page_size The page size for each node.
     * @return Oneself.
     */
    auto
    SetPageSize(                          //
        const size_t page_size) noexcept  //
        -> BuilderFor&
    {
      page_size_ = page_size;
      return *this;
    }

    /**
     * @param gc_interval_ms The interval of garbage collection [ms].
     * @return Oneself.
     * @note This value is ignored if a garbage collector is set.
     */
    auto
    SetGCInterval(                             //
        const size_t gc_interval_ms) noexcept  //
        -> BuilderFor&
    {
      gc_interval_ = gc_interval_ms;
      return *this;
    }

    /**
     * @param gc_thread_num The number of threads for garbage collection.
     * @return Oneself.
     * @note This value is ignored if a garbage collector is set.
     */
    auto
    SetGCThreadNum(                           //
        const size_t gc_thread_num) noexcept  //
        -> BuilderFor&
    {
      gc_thread_num_ = gc_thread_num;
      return *this;
    }

    /**
     * @param min_node_size The size threshold for invoking a merge-operation.
     * @return Oneself.
     */
    auto
    SetMinNodeSize(                           //
        const size_t min_node_size) noexcept  //
        -> BuilderFor&
    {
      min_node_size_ = min_node_size;
      return *this;
    }

    /**
     * @param max_merged_size The maximum size of merged nodes.
     * @return Oneself.
     */
    auto
    SetMaxMergedSize(                           //
        const size_t max_merged_size) noexcept  //
        -> BuilderFor&
    {
      max_merged_size_ = max_merged_size;
      return *this;
    }

    /**
     * @param scan_fallback The number of retries for copying each leaf node
     * before scans fall back to shared locks.
     * @return Oneself.
     */
    auto
    SetScanFallback(                          //
        const size_t scan_fallback) noexcept  //
        -> BuilderFor&
    {
      scan_fallback_ = scan_fallback;
      return *this;
    }

    /**
     * @param gc A garbage collector shared with other indexes.
     * @return Oneself.
     * @note A set garbage collector takes priority over the parameters of
     * garbage collection.
     */
    auto
    SetGC(                                //
        std::shared_ptr<GC> gc) noexcept  //
        -> BuilderFor&
    {
      gc_ = std::move(gc);
      return *this;
    }

   private:
    /*########################################################################*
     * Internal member variables
     *########################################################################*/

    /// @brief The page size for each node.
    size_t page_size_{kDefaultPageSize};

    /// @brief The interval of garbage collection [ms].
    size_t gc_interval_{kDefaultGCTime};

    /// @brief The number of threads for garbage collection.
    size_t gc_thread_num_{kDefaultGCThreadNum};

    /// @brief The size threshold for invoking a merge-operation (the default
    /// value is computed from the page size if not set).
    std::optional<size_t> min_node_size_{};

    /// @brief The maximum size of merged nodes (the default value is computed
    /// from the page size if not set).
    std::optional<size_t> max_merged_size_{};

    /// @brief The number of retries before scans fall back to shared locks
    /// (derived from the page size if not set).
    std::optional<size_t> scan_fallback_{};

    /// @brief A garbage collector shared with other indexes (if set).
    std::shared_ptr<GC> gc_{};
  };

 private:
  /*##########################################################################*
   * Internal constants
   *##########################################################################*/

  /// @brief The initial capacity of a node stack.
  static constexpr uint32_t kInitialHeight = component::kInitialHeight;

  /// @brief The maximum size of keys.
  static constexpr uint32_t kMaxKeySize = MaxSize<Key, kMaxVarKeySize>();

  /// @brief The maximum size of payloads.
  static constexpr uint32_t kMaxPaySize = MaxSize<Payload, kMaxVarPaySize>();

  /// @brief The expected length of records in leaf nodes for bulkloading.
  static constexpr size_t kExpLeafRecLen = sizeof(Key) + sizeof(Payload) + component::kMetaSize;

  /// @brief The expected length of records in inner nodes for bulkloading.
  static constexpr size_t kExpInnerRecLen =
      sizeof(Key) + component::kPtrSize + component::kMetaSize;

  /*##########################################################################*
   * Internal classes
   *##########################################################################*/

  /**
   * @brief A struct for owning nodes constructed by bulkloading.
   *
   * The owned nodes are released when an instance is destroyed (e.g., by an
   * exception) unless they are cleared before destruction.
   */
  struct BulkNodes {
    /*########################################################################*
     * Public constructors and assignment operators
     *########################################################################*/

    /**
     * @brief Construct a new object without any nodes.
     *
     * @param tree A B+tree that has constructed nodes.
     */
    explicit BulkNodes(  //
        const BTree* tree) noexcept
        : tree{tree}
    {
    }

    BulkNodes(  //
        BulkNodes&& obj) noexcept
        : tree{obj.tree}
        , nodes{std::exchange(obj.nodes, {})}
    {
    }

    BulkNodes(const BulkNodes&) = delete;
    auto operator=(const BulkNodes&) -> BulkNodes& = delete;
    auto operator=(BulkNodes&&) -> BulkNodes& = delete;

    /*########################################################################*
     * Public destructors
     *########################################################################*/

    /**
     * @brief Destroy the object and release the owned nodes.
     *
     * Since the owned nodes are not reachable from the root, they are released
     * immediately without garbage collection.
     */
    ~BulkNodes()
    {
      for (auto* const node : nodes) {
        tree->FreePage(node);
      }
    }

    /*########################################################################*
     * Public member variables
     *########################################################################*/

    /// @brief A B+tree that has constructed nodes.
    const BTree* tree{};

    /// @brief The owned nodes, which may include null pointers.
    std::vector<NodeHeader*> nodes{};
  };

  /*##########################################################################*
   * Internal utility functions
   *##########################################################################*/

  /**
   * @return A page for a new node.
   */
  [[nodiscard]]
  auto
  AllocPage()  //
      -> void*
  {
    auto* page = gc_->GetPageIfPossible(page_size_);
    if (!page) {
      page = ::operator new(page_size_, static_cast<std::align_val_t>(align_val_));
    }
    return page;
  }

  /**
   * @param page A page for a node.
   */
  void
  FreePage(  //
      void* const page) const noexcept
  {
    ::operator delete(page, static_cast<std::align_val_t>(align_val_));
  }

  /**
   * @brief Traverse all nodes and perform a given function.
   *
   * @tparam Func A class of functions that receive a node.
   * @param f A function to be performed to each node.
   */
  template <class Func>
  void
  TraverseAllNodes(  //
      const Func& f) const
  {
    std::vector<std::pair<NodeHeader*, uint32_t>> stack{};
    stack.reserve(kInitialHeight);
    stack.emplace_back(root_.load(kAcquire), 0);
    while (!stack.empty()) {
      auto& [node, pos] = stack.back();
      if (node->Level() > 0 && pos < node->RecNum()) {
        auto* const child = static_cast<InnerNode*>(node)->GetChild(pos++);
        stack.emplace_back(child, 0);
        continue;
      }

      f(node);
      stack.pop_back();
    }
  }

  /*##########################################################################*
   * Internal structure modification operations
   *##########################################################################*/

  /**
   * @brief Split a given node and insert a new down link.
   *
   * @param stack A stack of traversed nodes.
   * @param l_child A split-left node.
   * @param l_grd The SIX guard instance of a split-left node.
   */
  void
  Split(  //
      std::vector<NodeHeader*> stack,
      NodeHeader* const l_child,
      SIXGuard l_grd)
  {
    // keep the separator key in a local buffer until the down link is inserted
    alignas(alignof(KeyWOPtr)) std::byte key_buf[kMaxKeySize];
    Key key;
    uint32_t key_len;
    auto* const r_child = new (AllocPage()) NodeHeader{l_child, l_grd, key_buf, key, key_len};

    const auto level = l_child->Level() + 1;
    while (true) {
      if (stack.empty()) {  // create a new root
        auto* old_root = root_.load(kRelaxed);
        if (old_root == l_child) {
          auto* const root = new (AllocPage())
              InnerNode{page_size_, align_val_, level, key, key_len, l_child, r_child};
          if (root_.compare_exchange_strong(old_root, root, kRelease, kRelaxed)) break;
          FreePage(root);
        }
      }

      // insert a new down link
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len, level);
      if (!tmp_node) {  // the parent level has been removed
        std::this_thread::yield();
        continue;  // retry from the root creation with the empty stack
      }
      auto* const node = static_cast<InnerNode*>(tmp_node);
      auto [found, pos] = node->SearchRecord(key, key_len);
      auto six_grd = SIXGuard{grd.TryLockX(kSMOMask)};
      if (!six_grd) continue;  // another thread has modified the structure
      if (VerNE<kInsDelMask>(grd, six_grd)) {
        node->LinearSearch(key, pos, found);
      }
      assert(!found);
      node->InsertChild(pos, key, key_len, r_child, six_grd);
      if (!six_grd) break;

      Split(stack, node, std::move(six_grd));
      stack.emplace_back(node);
    }
  }

  /**
   * @brief Try to remove a down link and merge a given node.
   *
   * @param[in,out] stack A stack of traversed nodes.
   * @param[in] l_child A left child (to be merged) node.
   * @param[in] l_grd The SIX guard instance of a given child node.
   * @note If a given node has no live records (leaf nodes) or only one child
   * (inner nodes), this function ignores `max_merged_size_` and merges its
   * sibling as long as the merged node fits in a page.
   */
  void
  TryMerge(  //
      std::vector<NodeHeader*>& stack,
      NodeHeader* l_child,
      SIXGuard l_grd)
  {
    const auto level = l_child->Level() + 1;
    const auto is_empty = level == 1 ? static_cast<LeafNode*>(l_child)->IsAlmostEmpty()
                                     : static_cast<InnerNode*>(l_child)->IsAlmostEmpty();
    const size_t max_size = is_empty ? page_size_ : max_merged_size_;
    auto r_grd = l_child->GetMergeableSib(max_size);
    if (!r_grd) {  // remove a root node if possible
      auto* const root = root_.load(kRelaxed);
      if (root == l_child && root->IsRemovable()) {
        l_child = static_cast<InnerNode*>(root)->GetChild(0);  // a new root
        root_.store(l_child, kRelease);
        root->Remove(l_grd);
        gc_->AddGarbage(root, page_size_);
      }
      return;
    }

    alignas(alignof(KeyWOPtr)) std::byte key_buf[kMaxKeySize];
    const auto [key, key_len] = l_child->GetHighKey(key_buf);
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(root_, stack, key, key_len, level);
      if (!tmp_node) break;  // the parent level has been removed
      auto* const node = static_cast<InnerNode*>(tmp_node);
      auto [found, pos] = node->SearchRecord(key, key_len);
      if (!found) {
        if (!grd.VerifyVersion(kInsDelMask)) continue;
        break;  // a downlink has not been inserted yet or is leftmost in a node
      }
      auto six_grd = SIXGuard{grd.TryLockX(kSMOMask)};
      if (!six_grd) continue;  // another thread has modified the structure
      if (VerNE<kInsDelMask>(grd, six_grd)) {
        node->LinearSearch(key, pos, found);
        assert(found && pos > 0);
      }

      auto* const r_child = node->DeleteChild(pos, min_node_size_, six_grd);
      l_child->Merge(l_grd, r_child, r_grd);
      if (six_grd) {
        TryMerge(stack, node, std::move(six_grd));
      }
      gc_->AddGarbage(r_child, page_size_);
      break;
    }
  }

  /*##########################################################################*
   * Internal utilities for bulkload
   *##########################################################################*/

  /**
   * @brief Bulkload specified key/payload pairs with a single thread.
   *
   * Note that this function does not create a root node. The main process must
   * create a root node by using the nodes constructed by this function.
   *
   * @tparam Entry A container of a key/payload pair.
   * @param iter The begin position of target records.
   * @param n The number of entries.
   * @param leaf_fill The ratio of records to the capacity of leaf nodes.
   * @param inner_fill The ratio of records to the capacity of inner nodes.
   * @param has_prev A flag for indicating that the entry just before `iter`
   * exists (i.e., it is loaded by another thread).
   * @retval 1st: The height of a constructed tree.
   * @retval 2nd: Constructed nodes in the top level.
   * @retval 3rd: The owner of all the constructed nodes.
   * @throws std::invalid_argument if the entries are invalid. In this case,
   * the nodes constructed by this function are released.
   */
  template <class Entry>
  auto
  BulkloadWithSingleThread(  //
      BulkIter<Entry> iter,
      size_t n,
      const double leaf_fill,
      const double inner_fill,
      const bool has_prev = false)  //
      -> BulkResult
  {
    BulkNodes owner{this};
    uint32_t level = 0;
    auto nodes = ConstructSingleLevel<Entry>(iter, n, level++, leaf_fill, owner, has_prev);
    while (true) {
      n = nodes.size();
      // the upper levels are constructed with the other partial trees
      if (EstimateNodeNum<NodeEntry>(n, inner_fill) <= 2) break;
      nodes = ConstructSingleLevel<NodeEntry>(nodes.cbegin(), n, level++, inner_fill, owner);
    }
    return {level, std::move(nodes), std::move(owner)};
  }

  /**
   * @brief Bulkload specified key/payload pairs with multiple threads.
   *
   * This function divides the entries into `thread_num` partitions, constructs
   * a partial tree for each partition in parallel, and merges them. Note that
   * this function does not create a root node as `BulkloadWithSingleThread`.
   *
   * @tparam Entry A container of a key/payload pair.
   * @param entries All entries for bulkload.
   * @param thread_num The number of threads used for bulkload.
   * @param leaf_fill The ratio of records to the capacity of leaf nodes.
   * @param inner_fill The ratio of records to the capacity of inner nodes.
   * @retval 1st: The height of a constructed tree.
   * @retval 2nd: Constructed nodes in the top level.
   * @retval 3rd: The owner of all the constructed nodes.
   * @throws std::invalid_argument if the entries are invalid. In this case,
   * all the constructed nodes are released after the worker threads finish.
   */
  template <class Entry>
  auto
  BulkloadWithMultiThreads(  //
      const std::vector<Entry>& entries,
      const size_t thread_num,
      const double leaf_fill,
      const double inner_fill)  //
      -> BulkResult
  {
    // divide the entries into partitions whose sizes differ by at most one
    const auto rec_num = entries.size();
    std::vector<size_t> offsets(thread_num + 1);
    for (size_t i = 0; i < thread_num; ++i) {
      offsets[i + 1] = offsets[i] + ((rec_num + i) / thread_num);
    }

    // the partial trees are released with `results` if any task fails
    std::vector<std::optional<BulkResult>> results(thread_num);
    bulkload::RunTasksInParallel(thread_num, [&](const size_t id) {
      const auto begin = offsets[id];
      results[id].emplace(BulkloadWithSingleThread<Entry>(
          std::next(entries.cbegin(), static_cast<std::ptrdiff_t>(begin)), offsets[id + 1] - begin,
          leaf_fill, inner_fill, id > 0));
    });

    std::vector<BulkResult> trees{};
    trees.reserve(thread_num);
    for (auto& result : results) {
      // every task has succeeded if `RunTasksInParallel` returns
      assert(result);
      trees.emplace_back(std::move(*result));  // NOLINT(bugprone-unchecked-optional-access)
    }
    return MergePartialTrees(std::move(trees), inner_fill);
  }

  /**
   * @brief Merge partial trees constructed by multiple threads.
   *
   * This function aligns the height of the partial trees and links their
   * rightmost/leftmost nodes.
   *
   * @param trees The partial trees in key order.
   * @param inner_fill The ratio of records to the capacity of inner nodes.
   * @retval 1st: The height of a merged tree.
   * @retval 2nd: Constructed nodes in the top level.
   * @retval 3rd: The owner of all the constructed nodes.
   */
  auto
  MergePartialTrees(  //
      std::vector<BulkResult> trees,
      const double inner_fill)  //
      -> BulkResult
  {
    BulkNodes owner{this};
    uint32_t level = 0;
    for (auto& [p_level, p_nodes, p_owner] : trees) {
      owner.nodes.insert(owner.nodes.end(), p_owner.nodes.begin(), p_owner.nodes.end());
      p_owner.nodes.clear();  // the nodes remain in `p_owner` if insertion fails
      level = std::max(level, p_level);
    }

    size_t node_num = 0;
    for (auto& [p_level, p_nodes, p_owner] : trees) {
      for (auto cur = p_level; cur < level; ++cur) {
        p_nodes = ConstructSingleLevel<NodeEntry>(  //
            p_nodes.cbegin(), p_nodes.size(), cur, inner_fill, owner);
      }
      node_num += p_nodes.size();
    }

    std::vector<NodeEntry> nodes{};
    nodes.reserve(node_num);
    NodeHeader* prev_node = nullptr;
    for (const auto& [p_level, p_nodes, p_owner] : trees) {
      nodes.insert(nodes.end(), p_nodes.begin(), p_nodes.end());
      NodeHeader::LinkVerticalBorderNodes(prev_node, std::get<1>(p_nodes.front()));
      prev_node = std::get<1>(p_nodes.back());
    }
    return {level, std::move(nodes), std::move(owner)};
  }

  /**
   * @brief Estimate the number of nodes constructed from given entries.
   *
   * @tparam Entry A container of a key/payload pair.
   * @param n The number of entries.
   * @param fill_factor The ratio of records to the capacity of nodes.
   * @return The estimated number of nodes.
   * @note The estimation is exact for fixed-length keys/payloads, and it
   * assumes `sizeof(Key)` and `sizeof(Payload)` for variable-length ones.
   */
  template <class Entry>
  [[nodiscard]]
  constexpr auto
  EstimateNodeNum(  //
      const size_t n,
      const double fill_factor) const noexcept  //
      -> size_t
  {
    constexpr auto kRecLen = std::is_same_v<Entry, NodeEntry> ? kExpInnerRecLen : kExpLeafRecLen;
    const auto capacity =
        static_cast<double>(component::GetBulkCapacity<Key>(page_size_)) * fill_factor;
    const auto rec_num =
        std::max<size_t>(static_cast<size_t>(capacity) / kRecLen, component::kMinBulkRecNum);
    return (n + rec_num - 1) / rec_num;
  }

  /**
   * @brief Construct nodes based on given entries.
   *
   * @tparam Entry A container of a key/payload pair.
   * @param iter The begin position of target records.
   * @param n The number of entries.
   * @param level A target level to be constructed.
   * @param fill_factor The ratio of records to the capacity of nodes.
   * @param owner The owner of constructed nodes.
   * @param has_prev A flag for indicating that the entry just before `iter`
   * exists (only used for leaf nodes).
   * @return Constructed nodes.
   * @throws std::invalid_argument if the entries are invalid.
   * @note Since a slot for each node is reserved in `owner` before allocating
   * the node, `owner` covers all the nodes even if an exception is thrown.
   */
  template <class Entry>
  auto
  ConstructSingleLevel(  //
      BulkIter<Entry> iter,
      const size_t n,
      const uint32_t level,
      const double fill_factor,
      BulkNodes& owner,
      const bool has_prev = false)  //
      -> std::vector<NodeEntry>
  {
    const auto node_num = EstimateNodeNum<Entry>(n, fill_factor);
    std::vector<NodeEntry> nodes{};
    nodes.reserve(node_num);
    owner.nodes.reserve(owner.nodes.size() + node_num);

    const auto iter_end = std::next(iter, n);
    for (NodeHeader* prev_node = nullptr; iter < iter_end;) {
      auto*& slot = owner.nodes.emplace_back();
      slot = new (AllocPage()) NodeHeader{page_size_, align_val_, level};
      auto* const node = slot;

      // the first entry is verified in bulkloading before linking nodes
      const auto first = iter;
      if constexpr (std::is_same_v<Entry, NodeEntry>) {
        static_cast<InnerNode*>(node)->Bulkload(iter, iter_end, fill_factor);
      } else {
        static_cast<LeafNode*>(node)->Bulkload(iter, iter_end, fill_factor, has_prev || prev_node);
      }
      const auto [key, key_len] = ParseKey(*first);
      nodes.emplace_back(key, node, key_len);
      if (prev_node) {
        prev_node->LinkSiblingNode(node, key, key_len);
      }
      prev_node = node;
    }
    return nodes;
  }

  /*##########################################################################*
   * Internal verifiers
   *##########################################################################*/

  /**
   * @brief Verify that each node can store records of the maximum size.
   *
   * @param page_size The page size for each node.
   * @return The verified page size.
   * @throws std::invalid_argument if the page size is not a power of two in
   * [512, 65536] or too small for the maximum record size.
   * @note The maximum record size must be at most a third of the usable space
   * in a node, which guarantees that a split leaves at least one record in
   * each node.
   * @note This function is called in the member initializer lists so that the
   * page size is verified before allocating a root node.
   */
  [[nodiscard]]
  static auto
  VerifyPageSize(              //
      const size_t page_size)  //
      -> uint32_t
  {
    if (page_size < k512 || k64Ki < page_size || std::popcount(page_size) > 1) [[unlikely]] {
      throw std::invalid_argument{"The page size must be 512, 1024, 2048, ..., or 65536."};
    }

    constexpr uint32_t kMaxRecSize =  // a child pointer is the payload of inner nodes
        kMaxKeySize + (kMaxPaySize > component::kPtrSize ? kMaxPaySize : component::kPtrSize)
        + component::kMetaSize;
    const auto size = static_cast<uint32_t>(page_size);
    if (kMaxRecSize > (size - component::kHeaderSize) / 3) [[unlikely]] {
      throw std::invalid_argument{"The page size is too small to store records."};
    }
    return size;
  }

  /**
   * @brief Verify a given size threshold for invoking a merge-operation.
   *
   * @param min_node_size The size threshold for invoking a merge-operation
   * (`std::nullopt` for the default value).
   * @param page_size The verified page size for each node.
   * @param max_merged_size The verified maximum size of merged nodes.
   * @return The verified threshold, or `page_size / 8` (or `max_merged_size`
   * if smaller) if not given.
   * @throws std::invalid_argument if the threshold exceeds the maximum size of
   * merged nodes.
   * @note A node whose usage is between the maximum size of merged nodes and
   * the threshold would try merging on every deletion but always fail, so the
   * threshold must not exceed the maximum size.
   */
  [[nodiscard]]
  static auto
  VerifyMinNodeSize(  //
      const std::optional<size_t> min_node_size,
      const size_t page_size,
      const size_t max_merged_size)  //
      -> size_t
  {
    if (!min_node_size) {
      const auto def_size =
          static_cast<size_t>(static_cast<double>(page_size) * kDefaultMinNodeSizeRatio);
      return std::min(def_size, max_merged_size);
    }
    if (*min_node_size > max_merged_size) [[unlikely]] {
      throw std::invalid_argument{
          "The size threshold for merging must not exceed the maximum size of merged nodes."};
    }
    return *min_node_size;
  }

  /**
   * @brief Verify a given maximum size of merged nodes.
   *
   * @param max_merged_size The maximum size of merged nodes (`std::nullopt`
   * for the default value).
   * @param page_size The verified page size for each node.
   * @return The verified maximum size, or `page_size / 2` if not given.
   * @throws std::invalid_argument if the maximum size exceeds the page size.
   */
  [[nodiscard]]
  static auto
  VerifyMaxMergedSize(  //
      const std::optional<size_t> max_merged_size,
      const size_t page_size)  //
      -> size_t
  {
    const auto max_size = max_merged_size.value_or(  //
        static_cast<size_t>(static_cast<double>(page_size) * kDefaultMaxMergedSizeRatio));
    if (max_size > page_size) [[unlikely]] {
      throw std::invalid_argument{"The maximum size of merged nodes exceeds the page size."};
    }
    return max_size;
  }

  /**
   * @brief Check whether this index is empty for bulkloading.
   *
   * @throws std::logic_error if this index is not empty.
   * @note Since bulkloading replaces the root node, it would lose existing
   * records and nodes in a non-empty index. This function regards a root leaf
   * with only deleted records as non-empty.
   */
  void
  VerifyEmptiness() const
  {
    const auto* root = root_.load(kAcquire);
    if (root->Level() > 0 || root->RecNum() > 0) [[unlikely]] {
      throw std::logic_error{"Bulkloading requires an empty index."};
    }
  }

  /**
   * @brief Check whether a given fill factor is valid for bulkloading.
   *
   * @param fill_factor The ratio of records to the capacity of nodes.
   * @throws std::invalid_argument if the fill factor is not in (0, 1] or the
   * filled usage is less than the threshold for invoking a merge-operation.
   * @note The capacity excludes the space for a header and a highest key, but
   * the filled usage includes a header for comparing it with the threshold.
   */
  void
  VerifyFillFactor(  //
      const double fill_factor) const
  {
    bulkload::VerifyFillFactor(fill_factor);
    const auto capacity = static_cast<double>(component::GetBulkCapacity<Key>(page_size_));
    const auto filled_usage = component::kHeaderSize + (capacity * fill_factor);
    if (filled_usage < static_cast<double>(min_node_size_)) [[unlikely]] {
      throw std::invalid_argument{"The fill factor is too small to avoid merging."};
    }
  }

  /*##########################################################################*
   * Static assertions
   *##########################################################################*/

  static_assert(  //
      IsTriviallyCopyable<Key>(),
      "A key type must be trivially copyable (i.e., copyable with std::memcpy).");

  static_assert(  //
      IsTriviallyCopyable<Payload>(),
      "A payload type must be trivially copyable (i.e., copyable with std::memcpy).");

  /*##########################################################################*
   * Internal member variables
   *##########################################################################*/

  /// @brief The page size for each node.
  const uint32_t page_size_{};

  /// @brief The alignment size for each node.
  const uint32_t align_val_{static_cast<uint32_t>(GetAlignValOnVirtualPages(page_size_))};

  /// @brief The maximum size of merged nodes.
  /// @note This must be initialized before `min_node_size_` for verification.
  const size_t max_merged_size_{};

  /// @brief The size threshold for invoking a merge-operation.
  const size_t min_node_size_{};

  /// @brief The number of retries before scans fall back to shared locks.
  const size_t scan_fallback_{};

  /// @brief A garbage collector.
  std::shared_ptr<GC> gc_{};

  /// @brief The root node of this tree.
  std::atomic<NodeHeader*> root_{new (AllocPage()) NodeHeader{page_size_, align_val_, 0}};
};

/**
 * @brief B+trees for fixed-length payloads with APIs returning `std::optional`.
 *
 * @tparam Key A class of stored keys.
 * @tparam Payload A class of stored payloads.
 * @tparam Comp A comparator class for keys.
 * @tparam GC A garbage collector for reusing node pages.
 * @tparam Lock A class for locking each node.
 * @tparam Delta A class for representing delta updates.
 * @note This class is defined by inheritance instead of an alias template so
 * that it can receive pack expansions as its template arguments.
 */
template <class Key,
          class Payload,
          class Comp = std::less<Key>,
          class GC = ::dbgroup::memory::EpochBasedGC<>,
          ::dbgroup::lock::OptimisticallyLockable Lock = ::dbgroup::lock::OMCSLock,
          class Delta = Payload>
class BTreeFixLen : public FixLenWrapper<BTree<Key, Payload, Comp, GC, Lock, Delta>>
{
  /*##########################################################################*
   * Type aliases
   *##########################################################################*/

  using Index = BTree<Key, Payload, Comp, GC, Lock, Delta>;
  using Wrapper = FixLenWrapper<Index>;

 public:
  /*##########################################################################*
   * Public type declarations
   *##########################################################################*/

  /// @brief A class for constructing B+trees with given parameters.
  using Builder = typename Index::template BuilderFor<BTreeFixLen>;

  /*##########################################################################*
   * Public constructors and assignment operators
   *##########################################################################*/

  using Wrapper::Wrapper;
};

}  // namespace dbgroup::index::b_tree

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_B_TREE_HPP_
