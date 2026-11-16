/*
 * Copyright 2026 Database Group, Nagoya University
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

#ifndef B_TREE_DBGROUP_INDEX_B_TREE_ITERATOR_HPP_
#define B_TREE_DBGROUP_INDEX_B_TREE_ITERATOR_HPP_

// C++ standard libraries
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// our libraries
#include <dbgroup/constants.hpp>
#include <dbgroup/index/utility.hpp>
#include <dbgroup/lock/utility.hpp>
#include <dbgroup/thread/epoch_guard.hpp>

// local sources
#include "dbgroup/index/b_tree/component/common.hpp"
#include "dbgroup/index/b_tree/component/inner_node.hpp"
#include "dbgroup/index/b_tree/component/leaf_node.hpp"
#include "dbgroup/index/b_tree/component/node_header.hpp"
#include "dbgroup/index/b_tree/component/traversal.hpp"
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index::b_tree
{
/**
 * @brief A class for iterating through scan results of B+trees.
 *
 * This class scans the copies of leaf nodes, each of which is read
 * optimistically and verified with its version. When this class reaches the
 * end of a copied node, it searches the next (or previous) node again from the
 * root (or the stack of traversed nodes) to read the latest records.
 *
 * @tparam Key A class of stored keys.
 * @tparam Payload A class of stored payloads.
 * @tparam Comp A comparator class for keys.
 * @tparam Lock A class for locking each node.
 * @tparam kForward A flag for indicating forward or backward order.
 * @note Use `BTree::Scan` or `BTree::ScanBackward` to create this class
 * instead of calling its constructors directly.
 * @note The APIs of this class are not thread-safe.
 */
template <class Key,
          class Payload,
          class Comp,
          ::dbgroup::lock::OptimisticallyLockable Lock,
          bool kForward = true>
class Iterator
{
  /*##########################################################################*
   * Type aliases
   *##########################################################################*/

  using KeyWOPtr = std::remove_pointer_t<Key>;
  using PayWOPtr = WOPtr<Payload>;
  using GCGuard = ::dbgroup::thread::EpochGuard;
  using OptGuard = typename Lock::OptGuard;
  using NodeHeader = component::NodeHeader<Key, Comp, Lock>;
  using InnerNode = component::InnerNode<Key, Comp, Lock>;
  using LeafNode = component::LeafNode<Key, Comp, Lock>;
  using Stack = std::vector<std::tuple<NodeHeader*, int32_t, OptGuard>>;

 public:
  /*##########################################################################*
   * Public constructors and assignment operators
   *##########################################################################*/

  /**
   * @brief Construct an empty iterator.
   *
   */
  constexpr Iterator() = default;

  /**
   * @brief Construct a new iterator object.
   *
   * @param begin_key A pair of a begin key and its openness (true=closed).
   * @param end_key A pair of an end key and its openness (true=closed).
   * @param root The root pointer of a tree.
   * @param page A page for copying leaf nodes, which this iterator owns.
   * @param gc_grd A guard for protecting nodes from GC.
   * @param scan_fallback The number of retries for copying each leaf node before
   * falling back to shared locks.
   */
  Iterator(  //
      const ScanKey<Key>& begin_key,
      const ScanKey<Key>& end_key,
      const std::atomic<NodeHeader*>* root,
      void* const page,
      GCGuard&& gc_grd,
      const size_t scan_fallback)
      : node_{static_cast<LeafNode*>(page)}
      , root_{root}
      , scan_fallback_{scan_fallback}
      , gc_grd_{std::move(gc_grd)}
  {
    CopyEndKey(kForward ? end_key : begin_key);  // backward scans end at the begin key
    if constexpr (kForward) {
      pos_ = SearchBeginNode(begin_key);
    } else {
      pos_ = SearchEndNode(end_key);
    }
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
      , root_{obj.root_}
      , scan_fallback_{obj.scan_fallback_}
      , gc_grd_{std::move(obj.gc_grd_)}
      , stack_{std::move(obj.stack_)}
  {
    CopyEndKey(obj.end_key_);
    std::memcpy(key_, obj.key_, kMaxKeySize);
    std::memcpy(payload_, obj.payload_, kMaxPaySize);
  }

  auto
  operator=(                    //
      Iterator&& rhs) noexcept  //
      -> Iterator&
  {
    if (this == &rhs) return *this;

    if (node_) {  // release the current node before taking over
      FreeNode();
    }
    node_ = std::exchange(rhs.node_, nullptr);
    pos_ = rhs.pos_;
    end_pos_ = rhs.end_pos_;
    is_end_ = rhs.is_end_;
    key_len_ = rhs.key_len_;
    pay_len_ = rhs.pay_len_;
    root_ = rhs.root_;
    scan_fallback_ = rhs.scan_fallback_;
    CopyEndKey(rhs.end_key_);
    gc_grd_ = std::move(rhs.gc_grd_);
    stack_ = std::move(rhs.stack_);
    std::memcpy(key_, rhs.key_, kMaxKeySize);
    std::memcpy(payload_, rhs.payload_, kMaxPaySize);
    return *this;
  }

  // forbid copying
  Iterator(const Iterator&) = delete;
  auto operator=(const Iterator&) -> Iterator& = delete;

  /*##########################################################################*
   * Public destructors
   *##########################################################################*/

  ~Iterator()
  {
    if (node_) {
      FreeNode();
    }
  }

  /*##########################################################################*
   * Public operators for iterators
   *##########################################################################*/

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

  /*##########################################################################*
   * Public APIs
   *##########################################################################*/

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
  /*##########################################################################*
   * Internal constants
   *##########################################################################*/

  /// @brief The initial capacity of a node stack.
  static constexpr uint32_t kInitialHeight = component::kInitialHeight;

  /// @brief The maximum size of keys.
  static constexpr uint32_t kMaxKeySize = MaxSize<Key, kMaxVarKeySize>();

  /// @brief The maximum size of payloads.
  static constexpr uint32_t kMaxPaySize = MaxSize<Payload, kMaxVarPaySize>();

  /*##########################################################################*
   * Internal utilities for initialization
   *##########################################################################*/

  /**
   * @brief Copy the leaf node that includes a begin key for forward scans.
   *
   * @param begin_key A pair of a begin key and its openness (true=closed).
   * @return The begin position for scanning.
   */
  [[nodiscard]]
  auto
  SearchBeginNode(                    //
      const ScanKey<Key>& begin_key)  //
      -> int32_t
  {
    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    if (!begin_key) {
      auto [node, grd] = SearchLeftmostLeaf(stack);
      CopyLeaf(node, grd, [] { return true; });  // the leftmost node is never removed
      return 0;
    }

    const auto& [key, key_len, closed] = *begin_key;
    CopyLeafForward(stack, key, key_len);
    const auto [found, deleted, pos] = node_->CheckUniqueness(key, key_len);
    return pos + static_cast<int32_t>(found && !closed);
  }

  /**
   * @brief Copy the leaf node that includes an end key for backward scans.
   *
   * @param end_key A pair of an end key and its openness (true=closed).
   * @return The begin position for scanning.
   */
  [[nodiscard]]
  auto
  SearchEndNode(                    //
      const ScanKey<Key>& end_key)  //
      -> int32_t
  {
    stack_.reserve(kInitialHeight);
    if (!end_key) {
      while (true) {
        SearchRightmostLeaf();
        auto& entry = stack_.back();
        const auto* const node = std::get<0>(entry);
        if (CopyLeaf(node, std::get<OptGuard>(entry),
                     [&] { return !node->Removed() && !node->GetSibNode(); })) {
          break;
        }
      }
      return static_cast<int32_t>(node_->RecNum()) - 1;
    }

    const auto& [key, key_len, closed] = *end_key;
    CopyLeafBackward(key, key_len, !closed);
    const auto [found, deleted, pos] = node_->CheckUniqueness(key, key_len);
    return pos - static_cast<int32_t>(!found || deleted || !closed);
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
    auto* node = root_->load(kAcquire);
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
   * @note A found node is retained in the stack.
   */
  void
  SearchRightmostLeaf()
  {
    while (true) {
      if (stack_.empty()) {
        auto* const root = root_->load(kAcquire);
        stack_.emplace_back(root, 0, root->GetGuard());
      }

      while (true) {
        NodeHeader* child{};
        auto cnt = 0;
        auto& [node, pos, grd] = stack_.back();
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
        stack_.emplace_back(child, 0, child->GetGuard());
      }
    out:  // the current node has been removed or too old, so retry
      stack_.pop_back();
    }
  }

  /**
   * @brief Search a node that may have a target key in backward order.
   *
   * @param key A search key.
   * @param key_len The length of a search key.
   * @param open A flag for indicating open intervals.
   * @note A found node is retained in the stack.
   */
  void
  SearchNodeBackward(  //
      const Key& key,
      const size_t key_len,
      const bool open = true)
  {
    NodeHeader* child{};
    while (true) {
      if (stack_.empty()) {
        auto* const root = root_->load(kAcquire);
        stack_.emplace_back(root, 0, root->GetGuard());
      }

      while (true) {
        auto& [node, pos, grd] = stack_.back();
        while (true) {
          if (!component::SearchHorizontally(node, grd, key, open)) goto out;
          if (node->Level() == 0) return;

          auto* const inner = static_cast<InnerNode*>(node);
          pos = inner->SearchRecord(key, key_len).second - 1;
          child = inner->GetChild(pos--);
          if (grd.VerifyVersion(kInsDelMask)) break;
        }
        stack_.emplace_back(child, 0, child->GetGuard());
      }
    out:  // the current node has been removed or too old, so retry
      stack_.pop_back();
    }
  }

  /*##########################################################################*
   * Internal utilities for scanning
   *##########################################################################*/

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
      FreeNode();
      node_ = nullptr;
      return false;
    }

    if constexpr (kForward) {
      pos_ = SiblingScan();
    } else {
      pos_ = SiblingScanReverse();
    }
    node_->template SearchEndPosition<kForward>(end_key_, is_end_, end_pos_);
    return true;
  }

  /**
   * @brief Copy the next node for scanning.
   *
   * @return The begin position for scanning.
   */
  [[nodiscard]]
  auto
  SiblingScan()  //
      -> int32_t
  {
    alignas(alignof(KeyWOPtr)) std::byte key_buf[kMaxKeySize];
    const auto [key, key_len] = node_->GetHighKey(key_buf);

    std::vector<NodeHeader*> stack{};
    stack.reserve(kInitialHeight);
    stack.emplace_back(node_->GetSibNode());
    CopyLeafForward(stack, key, key_len);

    // deleted records are skipped when fetching, so start from the high key
    return node_->SearchRecord(key, key_len).second;
  }

  /**
   * @brief Copy the previous node for scanning.
   *
   * @return The begin position for scanning.
   */
  [[nodiscard]]
  auto
  SiblingScanReverse()  //
      -> int32_t
  {
    stack_.pop_back();
    while (!stack_.empty()) {
      auto& [node, pos, grd] = stack_.back();
      if (pos >= 0) {
        auto* const child = static_cast<InnerNode*>(node)->GetChild(pos--);
        if (grd.VerifyVersion(kInsDelMask)) {
          stack_.emplace_back(child, 0, child->GetGuard());
        }
        break;
      }
      stack_.pop_back();
    }

    alignas(alignof(KeyWOPtr)) std::byte key_buf[kMaxKeySize];
    const auto [key, key_len] = node_->GetLowKey(key_buf);
    CopyLeafBackward(key, key_len);

    return node_->SearchRecord(key, key_len).second - 1;
  }

  /*##########################################################################*
   * Internal utilities
   *##########################################################################*/

  /**
   * @brief Copy a leaf node into the page of this iterator.
   *
   * This function keeps using the given guard to count retries for each node,
   * and falls back to a shared lock if they exceed the limit. Since the next
   * verification releases the shared lock, a node is checked together with the
   * next copy instead of being verified separately.
   *
   * @tparam IsTarget A class of predicates for checking a node.
   * @param[in] node A source node.
   * @param[in,out] grd The guard instance of the source node, whose current
   * version guarantees that the node is a target.
   * @param[in] is_target A predicate for checking that the node is still a
   * target.
   * @retval true if the node has been copied consistently.
   * @retval false if the node may no longer be a target. The guard may have a
   * shared lock.
   */
  template <class IsTarget>
  auto
  CopyLeaf(  //
      const NodeHeader* const node,
      OptGuard& grd,
      const IsTarget& is_target)  //
      -> bool
  {
    do {
      std::memcpy(static_cast<void*>(node_), node, node->PageSize());
      if constexpr (requires { grd.VerifyVersion(kNoMask, scan_fallback_); }) {
        if (grd.VerifyVersion(kNoMask, scan_fallback_)) return true;
      } else {  // locks without shared modes (e.g., OptiQL) cannot fall back
        if (grd.VerifyVersion(kNoMask)) return true;
      }
    } while (is_target());
    return false;
  }

  /**
   * @brief Search and copy a leaf node that may have a key in forward order.
   *
   * @param[in,out] stack A stack of traversed nodes.
   * @param[in] key A search key.
   * @param[in] key_len The length of a search key.
   */
  void
  CopyLeafForward(  //
      std::vector<NodeHeader*>& stack,
      const Key& key,
      const size_t key_len)
  {
    while (true) {
      auto [tmp_node, grd] = component::SearchNode(*root_, stack, key, key_len);
      auto* const node = tmp_node;
      if (CopyLeaf(node, grd, [&] { return !node->Removed() && node->Include(key); })) return;
      stack.emplace_back(node);
    }
  }

  /**
   * @brief Search and copy a leaf node that may have a key in backward order.
   *
   * @param key A search key.
   * @param key_len The length of a search key.
   * @param open A flag for indicating open intervals.
   * @note A copied node is retained in the stack.
   */
  void
  CopyLeafBackward(  //
      const Key& key,
      const size_t key_len,
      const bool open = true)
  {
    while (true) {
      SearchNodeBackward(key, key_len, open);
      auto& entry = stack_.back();
      const auto* const node = std::get<0>(entry);
      if (CopyLeaf(node, std::get<OptGuard>(entry),
                   [&] { return !node->Removed() && node->Include(key, open); })) {
        return;
      }
    }
  }

  /**
   * @brief Set the end key of a scan range.
   *
   * @param end_key An end key given from a user or another iterator.
   * @note Variable-length keys are copied into this iterator so that callers
   * can release them.
   */
  void
  CopyEndKey(  //
      const ScanKey<Key>& end_key) noexcept
  {
    end_key_ = end_key;
    if constexpr (IsVarLenData<Key>()) {
      if (!end_key_) return;

      auto& [key, key_len, closed] = *end_key_;
      std::memcpy(&end_key_buf_[0], key, key_len);
      key = std::bit_cast<Key>(&end_key_buf_[0]);
    }
  }

  /**
   * @brief Release the page of the current node.
   *
   */
  void
  FreeNode() noexcept
  {
    ::operator delete(node_, static_cast<std::align_val_t>(node_->AlignVal()));
  }

  /*##########################################################################*
   * Internal member variables
   *##########################################################################*/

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

  /// @brief The root pointer of a tree.
  const std::atomic<NodeHeader*>* root_{};

  /// @brief The number of retries before falling back to shared locks.
  size_t scan_fallback_{kNoFallback};

  /// @brief The key to finish scanning (i.e., the begin key for backward
  /// scans).
  ScanKey<Key> end_key_{};

  /// @brief A buffer for retaining a variable-length end key.
  alignas(alignof(KeyWOPtr)) std::byte end_key_buf_[IsVarLenData<Key>() ? kMaxVarKeySize : 1]{};

  /// @brief The guard instance for preventing GC from reclaiming nodes.
  GCGuard gc_grd_{};

  /// @brief A stack of traversed nodes.
  /// @note This field is only used for backward scans.
  Stack stack_{};
};

}  // namespace dbgroup::index::b_tree

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_ITERATOR_HPP_
