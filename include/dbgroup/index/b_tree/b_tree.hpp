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
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <future>
#include <memory>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// our libraries
#include <dbgroup/constants.hpp>
#include <dbgroup/index/fix_len_wrapper.hpp>
#include <dbgroup/index/utility.hpp>
#include <dbgroup/lock/omcs_lock.hpp>
#include <dbgroup/lock/utility.hpp>
#include <dbgroup/memory/epoch_based_gc.hpp>
#include <dbgroup/memory/utility.hpp>
#include <dbgroup/thread/epoch_guard.hpp>

// local sources
#include "dbgroup/index/b_tree/component/common.hpp"
#include "dbgroup/index/b_tree/component/inner_node.hpp"
#include "dbgroup/index/b_tree/component/leaf_node.hpp"
#include "dbgroup/index/b_tree/component/node_header.hpp"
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
  using PayWOPtr = WOPtr<Payload>;
  using ScanKey = std::optional<std::tuple<Key, size_t, bool>>;

  using GCGuard = dbgroup::thread::EpochGuard;
  using OptGuard = typename Lock::OptGuard;
  using SIXGuard = typename Lock::SIXGuard;
  using XGuard = typename Lock::XGuard;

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
   * @note The APIs of this class are not thread-safe.
   */
  template <bool kForward = true>
  class Iterator;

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
   * @throws std::invalid_argument if the page size, the maximum size of merged
   * nodes, or the size threshold for invoking a merge-operation is invalid.
   */
  explicit BTree(  //
      const size_t page_size = kDefaultPageSize,
      const size_t gc_interval_ms = kDefaultGCTime,
      const size_t gc_thread_num = kDefaultGCThreadNum,
      const std::optional<size_t> min_node_size = std::nullopt,
      const std::optional<size_t> max_merged_size = std::nullopt)
      : page_size_{VerifyPageSize(page_size)}
      , max_merged_size_{VerifyMaxMergedSize(max_merged_size, page_size_)}
      , min_node_size_{VerifyMinNodeSize(min_node_size, page_size_, max_merged_size_)}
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
   * @throws std::invalid_argument if the garbage collector is `nullptr`, or
   * the page size, the maximum size of merged nodes, or the size threshold for
   * invoking a merge-operation is invalid.
   */
  explicit BTree(  //
      std::shared_ptr<GC> gc,
      const size_t page_size = kDefaultPageSize,
      const std::optional<size_t> min_node_size = std::nullopt,
      const std::optional<size_t> max_merged_size = std::nullopt)
      : page_size_{VerifyPageSize(page_size)}
      , max_merged_size_{VerifyMaxMergedSize(max_merged_size, page_size_)}
      , min_node_size_{VerifyMinNodeSize(min_node_size, page_size_, max_merged_size_)}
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
    VerifyKeyLength(key_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = SearchNode(stack, key);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      const auto [found, deleted, pos] = node->CheckUniqueness(key);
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
   */
  [[nodiscard]]
  auto
  Scan(  //
      const ScanKey& begin_key = std::nullopt,
      const ScanKey& end_key = std::nullopt)
  {
    VerifyScanKeys(begin_key, end_key);
    LeafNode* node;
    int32_t begin_pos;
    auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    auto* const tmp_page = AllocPage();
    if (begin_key) {
      const auto& [key, _, closed] = *begin_key;
      while (true) {
        auto [tmp_node, grd] = SearchNode(stack, key);
        std::memcpy(tmp_page, tmp_node, page_size_);
        if (grd.VerifyVersion(kNoMask)) break;
        stack.emplace_back(tmp_node);
      }
      node = static_cast<LeafNode*>(tmp_page);
      const auto [found, deleted, pos] = node->CheckUniqueness(key);
      begin_pos = pos + static_cast<int32_t>(found && !closed);
    } else {
      auto [tmp_node, grd] = SearchLeftmostLeaf(stack);
      do {
        std::memcpy(tmp_page, tmp_node, page_size_);
      } while (!grd.VerifyVersion(kNoMask));
      node = static_cast<LeafNode*>(tmp_page);
      begin_pos = 0;
    }

    constexpr bool kForward = true;
    return Iterator<kForward>{this, node, begin_pos, end_key, std::move(gc_grd)};
  }

  /**
   * @brief Perform a range scan in backward order with given keys.
   *
   * @param begin_key A pair of a begin key and its openness (true=closed).
   * @param end_key A pair of an end key and its openness (true=closed).
   * @return An iterator for accessing the records in backward order.
   * @throws std::invalid_argument if the length of a given key is invalid.
   */
  [[nodiscard]]
  auto
  ScanBackward(  //
      const ScanKey& begin_key = std::nullopt,
      const ScanKey& end_key = std::nullopt)
  {
    VerifyScanKeys(begin_key, end_key);
    LeafNode* node;
    int32_t begin_pos;
    auto gc_grd = gc_->CreateEpochGuard();

    std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>> stack{};
    stack.reserve(kInitialHeight);
    auto* const tmp_page = AllocPage();
    if (end_key) {
      const auto& [key, _, closed] = *end_key;
      while (true) {
        SearchNodeBackward(stack, key, !closed);
        auto& [tmp_node, _, grd] = stack.back();
        std::memcpy(tmp_page, tmp_node, page_size_);
        if (grd.VerifyVersion(kNoMask)) break;
      }
      node = static_cast<LeafNode*>(tmp_page);
      const auto [found, deleted, pos] = node->CheckUniqueness(key);
      begin_pos = pos - static_cast<int32_t>(!found || deleted || !closed);
    } else {
      while (true) {
        SearchRightmostLeaf(stack);
        auto& [tmp_node, _, grd] = stack.back();
        std::memcpy(tmp_page, tmp_node, page_size_);
        if (grd.VerifyVersion(kNoMask)) break;
      }
      node = static_cast<LeafNode*>(tmp_page);
      begin_pos = node->RecNum() - 1;
    }

    constexpr bool kBackward = false;
    return Iterator<kBackward>{
        this, node, begin_pos, begin_key, std::move(gc_grd), std::move(stack)};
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
    VerifyKeyLength(key_len);
    VerifyPayloadLength(pay_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = SearchNode(stack, key);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key);
      if (auto six_grd = grd.TryLockSIX(kSMOMask); six_grd) {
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
    VerifyKeyLength(key_len);
    VerifyPayloadLength(pay_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = SearchNode(stack, key);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key);
      if (found && !deleted) {
        node->CopyOldPayload(pos, old);
        if (grd.VerifyVersion(kNoMask)) return false;
      } else if (auto six_grd = grd.TryLockSIX(kSMOMask); six_grd) {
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
    VerifyKeyLength(key_len);
    VerifyPayloadLength<T>(pay_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = SearchNode(stack, key);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key);
      if (!found || deleted) {
        if (grd.VerifyVersion(kInsDelMask)) return false;
      } else if (auto six_grd = grd.TryLockSIX(kSMOMask); six_grd) {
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
    VerifyKeyLength(key_len);
    const auto gc_grd = gc_->CreateEpochGuard();

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    while (true) {
      auto [tmp_node, grd] = SearchNode(stack, key);
      auto* const node = static_cast<LeafNode*>(tmp_node);
      auto [found, deleted, pos] = node->CheckUniqueness(key);
      if (!found || deleted) {
        if (grd.VerifyVersion(kInsDelMask)) return false;
      } else if (auto six_grd = grd.TryLockSIX(kSMOMask); six_grd) {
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
   * must be unique and sorted in ascending order.
   *
   * @tparam Entry A container of a key/payload pair.
   * @param entries All entries for bulkload.
   * @param thread_num The number of threads used for bulkload.
   * @param leaf_fill The ratio of records to the capacity of leaf nodes.
   * @param inner_fill The ratio of records to the capacity of inner nodes.
   * @throws std::invalid_argument if the fill factors are invalid, or the
   * entries have invalid key/payload lengths or are not sorted without
   * duplicates.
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
      const double inner_fill = kDefaultInnerFillFactor)
  {
    static_assert(  //
        !IsVarLenData<Payload>() || std::tuple_size_v<Entry> == 4,
        "Bulkload entries for variable-length payloads must include their lengths.");
    VerifyFillFactor(leaf_fill);
    VerifyFillFactor(inner_fill);
    if (entries.empty()) return;
    VerifyEmptiness();

    // construct nodes owned by `owner` until they are linked to this tree
    const auto rec_num = entries.size();
    auto [level, nodes, owner] =
        (thread_num <= 1 || rec_num < thread_num)
            ? BulkloadWithSingleThread<Entry>(entries.cbegin(), rec_num, leaf_fill, inner_fill)
            : BulkloadWithMultiThreads<Entry>(entries, thread_num, leaf_fill, inner_fill);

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

  template <bool kForward>
  class Iterator
  {
   public:
    /*########################################################################*
     * Public constructors and assignment operators
     *########################################################################*/

    constexpr Iterator() = default;

    /**
     * @brief Construct a new iterator object.
     *
     * @param index A source index structure.
     * @param node The current scanning node.
     * @param begin_pos The begin position for scanning.
     * @param end_key The end key given from a user.
     * @param gc_grd The guard instance for preventing GC from reclaiming nodes.
     * @param stack A stack of traversed nodes.
     */
    Iterator(  //
        BTree* const index,
        LeafNode* const node,
        const int32_t begin_pos,
        const ScanKey& end_key,
        GCGuard gc_grd,
        std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>> stack = {})
        : node_{node}
        , pos_{begin_pos}
        , index_{index}
        , end_key_{end_key}
        , gc_grd_{std::move(gc_grd)}
        , stack_{std::move(stack)}
    {
      node_->template SearchEndPosition<kForward>(end_key_, is_end_, end_pos_);
      FetchRecord();
    }

    Iterator(  //
        Iterator&& obj) noexcept
        : node_{std::exchange(obj.node_, nullptr)}
        , pos_{obj.pos_}
        , end_pos_{obj.end_pos_}
        , is_end_{obj.is_end_}
        , key_len_{obj.key_len_}
        , pay_len_{obj.pay_len_}
        , index_{obj.index_}
        , end_key_{obj.end_key_}
        , gc_grd_{std::move(obj.gc_grd_)}
        , stack_{std::move(obj.stack_)}
    {
      std::memcpy(key_, obj.key_, kMaxKeySize);
      std::memcpy(payload_, obj.payload_, kMaxPaySize);
    }

    auto
    operator=(                    //
        Iterator&& rhs) noexcept  //
        -> Iterator&
    {
      if (this == &rhs) return *this;

      if (index_ && node_) {  // release the current node before taking over
        index_->FreePage(node_);
      }
      node_ = std::exchange(rhs.node_, nullptr);
      pos_ = rhs.pos_;
      end_pos_ = rhs.end_pos_;
      is_end_ = rhs.is_end_;
      key_len_ = rhs.key_len_;
      pay_len_ = rhs.pay_len_;
      index_ = rhs.index_;
      end_key_ = rhs.end_key_;
      gc_grd_ = std::move(rhs.gc_grd_);
      stack_ = std::move(rhs.stack_);
      std::memcpy(key_, rhs.key_, kMaxKeySize);
      std::memcpy(payload_, rhs.payload_, kMaxPaySize);
      return *this;
    }

    // forbid copying
    Iterator(const Iterator&) = delete;
    auto operator=(const Iterator&) -> Iterator& = delete;

    /*########################################################################*
     * Public destructors
     *########################################################################*/

    ~Iterator()
    {
      if (index_ && node_) {
        index_->FreePage(node_);
      }
    }

    /*########################################################################*
     * Public operators for iterators
     *########################################################################*/

    /**
     * @retval true if this iterator indicates a live record.
     * @retval false otherwise.
     */
    [[nodiscard]]
    constexpr explicit
    operator bool() const noexcept
    {
      return node_;
    }

    /**
     * @retval 1st: A key indicated by the iterator.
     * @retval 2nd: A payload indicated by the iterator.
     */
    [[nodiscard]]
    auto
    operator*() const noexcept  //
        -> std::pair<ReadOnly<Key>, ReadOnly<Payload>>
    {
      return {GetKey(), GetPayload()};
    }

    /**
     * @brief Forward the iterator.
     *
     */
    void
    operator++()
    {
      if constexpr (kForward) {
        ++pos_;
      } else {
        --pos_;
      }
      FetchRecord();
    }

    /*########################################################################*
     * Public APIs
     *########################################################################*/

    /**
     * @return A key indicated by the iterator.
     */
    [[nodiscard]]
    auto
    GetKey() const noexcept  //
        -> ReadOnly<Key>
    {
      const auto* const addr = std::bit_cast<const void*>(&key_[0]);
      if constexpr (IsVarLenData<Key>()) {
        return std::bit_cast<ReadOnly<Key>>(addr);
      } else {
        return *std::bit_cast<const Key*>(addr);
      }
    }

    /**
     * @return A payload indicated by the iterator.
     * @note For variable-length payloads, this function returns the pointer to
     * an internal buffer, which is invalidated by forwarding or destructing
     * this iterator.
     */
    [[nodiscard]]
    auto
    GetPayload() const noexcept  //
        -> ReadOnly<Payload>
    {
      const auto* const addr = std::bit_cast<const void*>(&payload_[0]);
      if constexpr (IsVarLenData<Payload>()) {
        return std::bit_cast<ReadOnly<Payload>>(addr);
      } else {
        return *std::bit_cast<const Payload*>(addr);
      }
    }

    /**
     * @return The length of a key indicated by the iterator.
     */
    [[nodiscard]]
    constexpr auto
    GetKeyLength() const noexcept  //
        -> size_t
    {
      return key_len_;
    }

    /**
     * @return The length of a payload indicated by the iterator.
     */
    [[nodiscard]]
    constexpr auto
    GetPayloadLength() const noexcept  //
        -> size_t
    {
      return pay_len_;
    }

   private:
    /*########################################################################*
     * Internal constants
     *########################################################################*/

    /// @brief The maximum size of keys.
    static constexpr uint32_t kMaxKeySize = component::MaxKeySize<Key>();

    /// @brief The maximum size of payloads.
    static constexpr uint32_t kMaxPaySize = component::MaxPaySize<Payload>();

    /*########################################################################*
     * Internal utilities
     *########################################################################*/

    /**
     * @brief Fetch the record of the current position from a node.
     *
     * @note This function only reads records in the current node, and moves
     * to a sibling node via `MoveToSiblingNode` (a slow path) if needed.
     */
    void
    FetchRecord()
    {
      do {
        if constexpr (kForward) {
          for (; pos_ < end_pos_; ++pos_) {
            if (node_->CopyRecordTo(pos_, key_, key_len_, payload_, pay_len_)) return;
          }
        } else {
          for (; pos_ >= end_pos_; --pos_) {
            if (node_->CopyRecordTo(pos_, key_, key_len_, payload_, pay_len_)) return;
          }
        }
      } while (MoveToSiblingNode());
    }

    /**
     * @brief Move to the next (or previous) node for scanning.
     *
     * @retval true if this iterator moves to a sibling node.
     * @retval false if this iterator reaches the end of the scan range.
     * @note This function is not inlined so that `FetchRecord` keeps only the
     * hot path for reading records in the current node.
     */
    [[gnu::noinline]]
    auto
    MoveToSiblingNode()  //
        -> bool
    {
      if (is_end_) {
        index_->FreePage(node_);
        node_ = nullptr;
        return false;
      }

      if constexpr (kForward) {
        pos_ = index_->SiblingScan(node_);
      } else {
        pos_ = index_->SiblingScanReverse(node_, stack_);
      }
      node_->template SearchEndPosition<kForward>(end_key_, is_end_, end_pos_);
      return true;
    }

    /*########################################################################*
     * Internal member variables
     *########################################################################*/

    /// @brief The current scanning node.
    LeafNode* node_{};

    /// @brief The position of the current record.
    int32_t pos_{};

    /// @brief The end position of records in the node.
    int32_t end_pos_{};

    /// @brief A flag for indicating a current node is rightmost in scan-range.
    bool is_end_{};

    /// @brief The key of the current record.
    alignas(alignof(KeyWOPtr)) std::byte key_[kMaxKeySize]{};

    /// @brief The payload of the current record.
    alignas(alignof(PayWOPtr)) std::byte payload_[kMaxPaySize]{};

    /// @brief The length of the current key.
    uint32_t key_len_{};

    /// @brief The length of the current payload.
    uint32_t pay_len_{};

    /// @brief A source index structure.
    const BTree* index_{};

    /// @brief The end key given from a user.
    ScanKey end_key_{};

    /// @brief The guard instance for preventing GC from reclaiming nodes.
    GCGuard gc_grd_{};

    /// @brief A stack of traversed nodes.
    /// @note This field is only used for backward scan.
    std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>> stack_{};
  };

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
        return std::make_unique<T>(gc_, page_size_, min_node_size_, max_merged_size_);
      }
      return std::make_unique<T>(  //
          page_size_, gc_interval_, gc_thread_num_, min_node_size_, max_merged_size_);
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

    /// @brief A garbage collector shared with other indexes (if set).
    std::shared_ptr<GC> gc_{};
  };

 private:
  /*##########################################################################*
   * Internal constants
   *##########################################################################*/

  /// @brief The initial capacity of a node stack.
  static constexpr uint32_t kInitialHeight = 8;

  /// @brief The maximum size of payloads.
  static constexpr uint32_t kMaxPaySize = component::MaxPaySize<Payload>();

  /// @brief The expected size of records.
  static constexpr uint32_t kRecSize = (sizeof(Key) + kMaxPaySize + kWordSize);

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
   * @brief Search a node that may have a target key.
   *
   * @param[in,out] stack A stack of traversed nodes.
   * @param[in] key A search key.
   * @param[in] level The bottom level of search space.
   * @retval 1st: A node if the appropriate target is found.
   * @retval 1st: `nullptr` otherwise.
   * @retval 2nd: The lock guard of a found node.
   * @note `nullptr` is returned only when the stack is empty; the root has been
   * removed by a concurrent merge.
   */
  [[nodiscard]]
  auto
  SearchNode(  //
      std::vector<NodeHeader*>& stack,
      const Key& key,
      const uint32_t level = 0) const  //
      -> std::pair<NodeHeader*, OptGuard>
  {
    NodeHeader* node;
    while (true) {
      if (stack.empty()) {
        node = root_.load(kAcquire);
        if (node->Level() < level) return {nullptr, OptGuard{}};
      } else {
        node = stack.back();
        stack.pop_back();
      }
      while (true) {
        NodeHeader* child{};
        auto grd = node->GetGuard();
        while (true) {
          if (!SearchHorizontally(node, grd, key)) goto out;
          if (node->Level() == level) return {node, std::move(grd)};

          child = static_cast<InnerNode*>(node)->SearchChild(key);
          if (grd.VerifyVersion(kInsDelMask)) break;
        }
        stack.emplace_back(std::exchange(node, child));
      }
    out:;  // the current node has been removed or too old, so retry
    }
  }

  /**
   * @brief Search a target node horizontally.
   *
   * @param[in,out] node A target node.
   * @param[in,out] grd The guard instance of a target node.
   * @param[in] key A search key.
   * @param[in] reverse A flag for searching in reverse order.
   * @retval true if a container node has been found.
   * @retval false otherwise.
   */
  [[nodiscard]]
  static auto
  SearchHorizontally(  //
      NodeHeader*& node,
      OptGuard& grd,
      const Key& key,
      const bool reverse = false) noexcept  //
      -> bool
  {
    uint32_t i = 0;
    while (true) {
      auto* const sib_node = node->GetSibNode();
      const auto removed = node->Removed();
      const auto included = node->Include(key, reverse);
      if (!grd.VerifyVersion(kSMOMask)) continue;

      if (!removed && included) return true;
      if (!sib_node || i++ > 0) return false;  // the traversed path may be too old

      node = sib_node;
      grd = node->GetGuard();
    }
  }

  /**
   * @brief Search a node that may have a target key.
   *
   * @param[in,out] stack A stack of traversed nodes.
   * @param[in] key A search key.
   * @param[in] open A flag for indicating open intervals.
   * @note A found node is retained in the stack.
   */
  void
  SearchNodeBackward(  //
      std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>>& stack,
      const Key& key,
      const bool open = true) const
  {
    NodeHeader* child{};
    while (true) {
      if (stack.empty()) {
        auto* const root = root_.load(kAcquire);
        stack.emplace_back(root, 0, root->GetGuard());
      }

      while (true) {
        auto& [node, pos, grd] = stack.back();
        while (true) {
          if (!SearchHorizontally(node, grd, key, open)) goto out;
          if (node->Level() == 0) return;

          auto* const inner = static_cast<InnerNode*>(node);
          pos = inner->SearchRecord(key).second - 1;
          child = inner->GetChild(pos--);
          if (grd.VerifyVersion(kInsDelMask)) break;
        }
        stack.emplace_back(child, 0, child->GetGuard());
      }
    out:  // the current node has been removed or too old, so retry
      stack.pop_back();
    }
  }

  /**
   * @brief Search the leftmost leaf node.
   *
   * @param[in,out] stack A stack of traversed nodes.
   * @retval 1st: The leftmost node.
   * @retval 2nd: The lock guard of the leftmost node.
   */
  [[nodiscard]]
  auto
  SearchLeftmostLeaf(                         //
      std::vector<NodeHeader*>& stack) const  //
      -> std::pair<LeafNode*, OptGuard>
  {
    auto* node = root_.load(kAcquire);
    while (true) {
      if (node->Level() == 0) return {static_cast<LeafNode*>(node), node->GetGuard()};

      NodeHeader* child{};
      auto grd = node->GetGuard();
      do {
        child = static_cast<InnerNode*>(node)->GetChild(0);
      } while (!grd.VerifyVersion(kInsDelMask));
      stack.emplace_back(std::exchange(node, child));
    }
  }

  /**
   * @brief Search the rightmost leaf node.
   *
   * @param[in,out] stack A stack of traversed nodes.
   */
  void
  SearchRightmostLeaf(  //
      std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>>& stack) const
  {
    while (true) {
      if (stack.empty()) {
        auto* const root = root_.load(kAcquire);
        stack.emplace_back(root, 0, root->GetGuard());
      }

      while (true) {
        NodeHeader* child{};
        auto cnt = 0;
        auto& [node, pos, grd] = stack.back();
        while (true) {
          const auto removed = node->Removed();
          auto* const sib = node->GetSibNode();
          if (!grd.VerifyVersion(kSMOMask)) continue;

          if (!removed && !sib) {
            if (node->Level() == 0) return;
            pos = node->RecNum() - 1;
            child = static_cast<InnerNode*>(node)->GetChild(pos--);
            if (grd.VerifyVersion(kInsDelMask)) break;
            continue;
          }

          if ((removed && !sib) || (sib && cnt++ > 0)) goto out;
          node = sib;
          grd = node->GetGuard();
        }
        stack.emplace_back(child, 0, child->GetGuard());
      }
    out:  // the current node has been removed or too old, so retry
      stack.pop_back();
    }
  }

  /**
   * @brief Go to the next node for scanning.
   *
   * @param[in,out] node A target node.
   * @return The begin position for scanning.
   */
  [[nodiscard]]
  auto
  SiblingScan(                //
      LeafNode*& node) const  //
      -> int32_t
  {
    OptGuard grd{};
    NodeHeader* sib_node = node->GetSibNode();
    const auto key = node->GetHighKey().first;

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    do {
      stack.emplace_back(sib_node);
      std::tie(sib_node, grd) = SearchNode(stack, key);
      std::memcpy(static_cast<void*>(node), sib_node, page_size_);
    } while (!grd.VerifyVersion(kNoMask));

    // deleted records are skipped when fetching, so start from the high key
    const auto pos = node->SearchRecord(key).second;
    if constexpr (IsVarLenData<Key>()) {
      ::dbgroup::memory::Release<KeyWOPtr>(key);
    }
    return pos;
  }

  /**
   * @brief Go to the previous node for scanning.
   *
   * @param[in,out] node A target node.
   * @param[in,out] stack A stack of traversed nodes.
   * @return The begin position for scanning.
   */
  [[nodiscard]]
  auto
  SiblingScanReverse(  //
      LeafNode*& node,
      std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>>& stack) const  //
      -> int32_t
  {
    stack.pop_back();
    while (!stack.empty()) {
      auto& [node, pos, grd] = stack.back();
      if (pos >= 0) {
        auto* const child = static_cast<InnerNode*>(node)->GetChild(pos--);
        if (grd.VerifyVersion(kInsDelMask)) {
          stack.emplace_back(child, 0, child->GetGuard());
        }
        break;
      }
      stack.pop_back();
    }

    const auto key = node->GetLowKey();
    while (true) {
      SearchNodeBackward(stack, key);
      auto& [tmp_node, _, grd] = stack.back();
      std::memcpy(static_cast<void*>(node), tmp_node, page_size_);
      if (grd.VerifyVersion(kNoMask)) break;
    }

    const auto pos = node->SearchRecord(key).second - 1;
    if constexpr (IsVarLenData<Key>()) {
      ::dbgroup::memory::Release<KeyWOPtr>(key);
    }
    return pos;
  }

  /**
   * @brief Traverse all nodes and perform a given function.
   *
   * @param f A function to be performed to each node.
   */
  void
  TraverseAllNodes(  //
      std::function<void(NodeHeader*)> f) const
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
    Key key;
    uint32_t key_len;
    auto* const r_child = new (AllocPage()) NodeHeader{l_child, l_grd, key, key_len};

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
      auto [tmp_node, grd] = SearchNode(stack, key, level);
      if (!tmp_node) {  // the parent level has been removed
        std::this_thread::yield();
        continue;  // retry from the root creation with the empty stack
      }
      auto* const node = static_cast<InnerNode*>(tmp_node);
      auto [found, pos] = node->SearchRecord(key);
      auto six_grd = grd.TryLockSIX(kSMOMask);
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
    if constexpr (IsVarLenData<Key>()) {
      ::dbgroup::memory::Release<KeyWOPtr>(key);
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

    const auto key = l_child->GetHighKey().first;
    while (true) {
      auto [tmp_node, grd] = SearchNode(stack, key, level);
      if (!tmp_node) break;  // the parent level has been removed
      auto* const node = static_cast<InnerNode*>(tmp_node);
      auto [found, pos] = node->SearchRecord(key);
      if (!found) {
        if (!grd.VerifyVersion(kInsDelMask)) continue;
        break;  // a downlink has not been inserted yet or is leftmost in a node
      }
      auto six_grd = grd.TryLockSIX(kSMOMask);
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
    if constexpr (IsVarLenData<Key>()) {
      ::dbgroup::memory::Release<KeyWOPtr>(key);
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
      if (n < 2UL * (page_size_ / kRecSize)) break;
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
    // the destructors of futures wait for the running worker threads
    std::vector<std::future<BulkResult>> futures{};
    futures.reserve(thread_num);
    auto iter = entries.cbegin();
    const auto rec_num = entries.size();
    for (size_t i = 0; i < thread_num; ++i) {
      const size_t n = (rec_num + i) / thread_num;
      futures.emplace_back(
          std::async(std::launch::async, [this, iter, n, leaf_fill, inner_fill, has_prev = i > 0] {
            return BulkloadWithSingleThread<Entry>(iter, n, leaf_fill, inner_fill, has_prev);
          }));
      iter += n;
    }

    std::vector<BulkResult> trees{};
    trees.reserve(thread_num);
    for (auto& future : futures) {
      trees.emplace_back(future.get());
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

    std::vector<NodeEntry> nodes{};
    nodes.reserve(2UL * (page_size_ / kRecSize) * trees.size());
    NodeHeader* prev_node = nullptr;
    for (auto& [p_level, p_nodes, p_owner] : trees) {
      for (auto cur = p_level; cur < level; ++cur) {
        p_nodes = ConstructSingleLevel<NodeEntry>(  //
            p_nodes.cbegin(), p_nodes.size(), cur, inner_fill, owner);
      }
      nodes.insert(nodes.end(), p_nodes.begin(), p_nodes.end());
      NodeHeader::LinkVerticalBorderNodes(prev_node, std::get<1>(p_nodes.front()));
      prev_node = std::get<1>(p_nodes.back());
    }
    return {level, std::move(nodes), std::move(owner)};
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
    std::vector<NodeEntry> nodes{};
    nodes.reserve((n / (page_size_ / kRecSize)) + 1);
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

    constexpr uint32_t kMaxKeySize = component::MaxKeySize<Key>();
    constexpr uint32_t kMaxRecSize =  // a child pointer is the payload of inner nodes
        kMaxKeySize + (kMaxPaySize > component::kPtrSize ? kMaxPaySize : component::kPtrSize)
        + component::kMetaSize;
    const auto size = static_cast<uint32_t>(page_size);
    const uint32_t max_split_size = component::kHeaderSize  // NOLINTBEGIN
                                    + (size - component::kHeaderSize) * 0.75 + kMaxRecSize * 0.5
                                    + kMaxKeySize;  // NOLINTEND
    if (max_split_size > size || kMaxRecSize > (size - component::kHeaderSize) / 3) [[unlikely]] {
      throw std::invalid_argument{"The page size is too small to store records."};
    }
    return size;
  }

  /**
   * @brief Verify a shared garbage collector.
   *
   * @param gc A garbage collector shared with other indexes.
   * @return The verified garbage collector.
   * @throws std::invalid_argument if the garbage collector is `nullptr`.
   * @note This function is called in the member initializer list so that the
   * garbage collector is verified before allocating a root node.
   */
  [[nodiscard]]
  static auto
  VerifyGC(                    //
      std::shared_ptr<GC> gc)  //
      -> std::shared_ptr<GC>
  {
    if (!gc) [[unlikely]] {
      throw std::invalid_argument{"The garbage collector must not be nullptr."};
    }
    return gc;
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
    if (std::isnan(fill_factor) || fill_factor <= 0.0 || fill_factor > 1.0) [[unlikely]] {
      throw std::invalid_argument{"The fill factor must be in (0, 1]."};
    }
    const auto capacity = static_cast<double>(component::GetBulkCapacity<Key>(page_size_));
    const auto filled_usage = component::kHeaderSize + (capacity * fill_factor);
    if (filled_usage < static_cast<double>(min_node_size_)) [[unlikely]] {
      throw std::invalid_argument{"The fill factor is too small to avoid merging."};
    }
  }

  /**
   * @brief Check whether a given key length is valid.
   *
   * Variable-length keys must have from one to `kMaxVarKeySize` bytes, and
   * fixed-length keys must have just `sizeof(Key)` bytes.
   *
   * @param key_len The length of a target key.
   * @throws std::invalid_argument if the key length is invalid.
   */
  static void
  VerifyKeyLength(  //
      const size_t key_len)
  {
    component::VerifyKeyLength<Key>(key_len);
  }

  /**
   * @brief Check whether a given payload length is valid.
   *
   * Variable-length payloads must have at most `kMaxVarPaySize` bytes, and
   * fixed-length payloads must have just `sizeof(T)` bytes.
   *
   * @tparam T A payload class (`Payload` or `Delta`).
   * @param pay_len The length of a target payload.
   * @throws std::invalid_argument if the payload length is invalid.
   */
  template <class T = Payload>
  static void
  VerifyPayloadLength(  //
      const size_t pay_len)
  {
    component::VerifyPayloadLength<T>(pay_len);
  }

  /**
   * @brief Check whether given scan keys have valid lengths.
   *
   * @param begin_key A begin key of a range scan (if exist).
   * @param end_key An end key of a range scan (if exist).
   * @throws std::invalid_argument if the length of a given key is invalid.
   */
  static void
  VerifyScanKeys(  //
      const ScanKey& begin_key,
      const ScanKey& end_key)
  {
    if (begin_key) {
      VerifyKeyLength(std::get<1>(*begin_key));
    }
    if (end_key) {
      VerifyKeyLength(std::get<1>(*end_key));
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
