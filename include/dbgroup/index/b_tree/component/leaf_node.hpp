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

#ifndef B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_LEAF_NODE_HPP_
#define B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_LEAF_NODE_HPP_

// C++ standard libraries
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <stdexcept>
#include <tuple>
#include <utility>

// our libraries
#include <dbgroup/index/utility.hpp>
#include <dbgroup/lock/utility.hpp>

// local sources
#include "dbgroup/index/b_tree/component/common.hpp"
#include "dbgroup/index/b_tree/component/metadata.hpp"
#include "dbgroup/index/b_tree/component/node_header.hpp"
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index::b_tree::component
{
/**
 * @brief A class for representing leaf nodes in B+trees.
 *
 * @tparam Key A target key class.
 * @tparam Comp A comparator class for keys.
 * @tparam Lock A lock class for concurrency controls.
 */
template <class Key,  //
          class Comp,
          ::dbgroup::lock::OptimisticallyLockable Lock>
class LeafNode : public NodeHeader<Key, Comp, Lock>
{
  /*##########################################################################*
   * Type aliases
   *##########################################################################*/

  using Header = NodeHeader<Key, Comp, Lock>;

  // header members used in this class
  using Header::GetKey;
  using Header::hk_len_;
  using Header::kLess;
  using Header::leftmost_;
  using Header::meta_arr_;
  using Header::offset_;
  using Header::page_size_;
  using Header::rec_num_;
  using Header::sib_node_;
  using Header::usage_;
  using typename Header::SIXGuard;
  using typename Header::XGuard;

 public:
  /*##########################################################################*
   * Public constructors and assignment operators
   *##########################################################################*/

  LeafNode(const LeafNode&) = delete;
  LeafNode(LeafNode&&) = delete;

  auto operator=(const LeafNode&) -> LeafNode& = delete;
  auto operator=(LeafNode&&) -> LeafNode& = delete;

  /*##########################################################################*
   * Public destructors
   *##########################################################################*/

  /**
   * @brief Destroy the node object.
   *
   */
  ~LeafNode() = default;

  /*##########################################################################*
   * Public utilities
   *##########################################################################*/

  /**
   * @retval true if this node has no live records.
   * @retval false otherwise.
   * @note The lowest record remains even if it has been logically deleted, and
   * only it is counted in `usage_` among deleted records. Thus, this node is
   * empty if the lowest record has been deleted and `usage_` consists of only
   * the record and a highest key.
   */
  [[nodiscard]]
  constexpr auto
  IsAlmostEmpty() const noexcept  //
      -> bool
  {
    if (rec_num_ == 0) return true;
    const auto meta = meta_arr_[0];
    return meta.deleted && usage_ == hk_len_ + meta.rec_len + kMetaSize;
  }

  /**
   * @param buf A buffer that has `kMaxKeySize` bytes (only used for
   * variable-length keys).
   * @retval 1st: The lowest key.
   * @retval 2nd: The length of the lowest key.
   * @note For variable-length keys, the returned key refers to the given
   * buffer, and so it is not overwritten by loading other keys.
   */
  [[nodiscard]]
  auto
  GetLowKey(                                                 //
      [[maybe_unused]] std::byte* const buf) const noexcept  //
      -> std::pair<Key, size_t>
  {
    assert(rec_num_ > 0);

    Key key;
    const auto meta = meta_arr_[0];
    const auto* const src_addr = ShiftAddr(this, meta.offset);
    if constexpr (IsVarLenData<Key>()) {
      key = std::bit_cast<Key>(buf);
      std::memcpy(key, src_addr, meta.key_len);
    } else {
      std::memcpy(&key, src_addr, sizeof(Key));
    }
    return {key, meta.key_len};
  }

  /**
   * @brief Get the position of a search key using binary search.
   *
   * @param key A search key.
   * @param key_len The length of a search key.
   * @retval 1st: true if a target key is found.
   * @retval 1st: false otherwise.
   * @retval 2nd: The position of a found record.
   * @note If no specified key is in this node, this returns the minimum
   * position greater than the specified key.
   */
  [[nodiscard]]
  auto
  SearchRecord(  //
      const Key& key,
      const size_t key_len) const noexcept  //
      -> std::pair<bool, int32_t>
  {
    return this->SearchRecordImpl(key, key_len, 0);
  }

  /**
   * @brief Get the position of a search key using linear search.
   *
   * @param[in] key A search key.
   * @param[in,out] pos The position of a target record.
   * @param[out] found true if a target record is found.
   * @retval true if the found record has been deleted.
   * @retval false otherwise.
   */
  auto
  LinearSearch(  //
      const Key& key,
      int32_t& pos,
      bool& found) const noexcept  //
      -> bool
  {
    const int32_t rec_num = rec_num_;
    if (pos >= rec_num) {
      pos = rec_num - 1;
    }
    return this->LinearSearchImpl(key, pos, found, 0);
  }

  /**
   * @brief Get the position of a search key using binary search.
   *
   * @param key A search key.
   * @param key_len The length of a search key.
   * @retval 1st: true if a target key is found.
   * @retval 1st: false otherwise.
   * @retval 2nd: true if a target record is deleted.
   * @retval 2nd: false otherwise.
   * @retval 3rd: The position of a found record.
   * @note If no specified key is in this node, this returns the minimum
   * position greater than the specified key.
   */
  [[nodiscard]]
  auto
  CheckUniqueness(  //
      const Key& key,
      const size_t key_len) const noexcept  //
      -> std::tuple<bool, bool, int32_t>
  {
    const auto [found, pos] = SearchRecord(key, key_len);
    return {found, meta_arr_[pos].deleted, pos};
  }

  /*##########################################################################*
   * Public read utilities
   *##########################################################################*/

  /**
   * @brief Copy the payload of a given position.
   *
   * @param[in] pos A target record position.
   * @param[out] out_pay A destination buffer of at least `max_len` bytes.
   * @param[in] max_len The maximum length of payloads.
   * @return The length of the copied payload.
   * @note This function may read corrupted metadata due to OCC, so it checks
   * the length before copying.
   */
  auto
  ReadPayload(  //
      const int32_t pos,
      void* const out_pay,
      const uint32_t max_len) const noexcept  //
      -> uint32_t
  {
    const auto meta = meta_arr_[pos];
    const auto pay_len = meta.GetPayLen();
    const auto offset = meta.GetPayOff();
    if (pay_len > max_len || offset + pay_len > page_size_) [[unlikely]] {
      return 0;  // read corrupted data due to OCC
    }
    std::memcpy(out_pay, ShiftAddr(this, offset), pay_len);
    return pay_len;
  }

  /**
   * @brief Copy the payload of a given position if requested.
   *
   * @tparam Buf A payload buffer class (i.e., `BTree::PayloadBuf`).
   * @param[in] pos A target record position.
   * @param[out] out A buffer for storing a payload (ignored if nullptr).
   */
  template <class Buf>
  void
  CopyOldPayload(  //
      const int32_t pos,
      Buf* const out) const noexcept
  {
    if (!out) return;
    out->len = ReadPayload(pos, &(out->data[0]), sizeof(out->data));
  }

  /**
   * @brief Copy a record if exist.
   *
   * @param[in] pos A position to be copied.
   * @param[out] key A destination address for a key.
   * @param[out] key_len The length of a copied key.
   * @param[out] payload A destination address for a payload.
   * @param[out] pay_len The length of a copied payload.
   * @retval true if a target record is active (not deleted).
   * @retval false otherwise.
   */
  [[nodiscard]]
  auto
  CopyRecordTo(  //
      const int32_t pos,
      void* const key,
      uint32_t& key_len,
      void* const payload,
      uint32_t& pay_len) const noexcept  //
      -> bool
  {
    const auto meta = meta_arr_[pos];
    if (meta.deleted) return false;

    key_len = meta.key_len;
    pay_len = meta.GetPayLen();
    std::memcpy(key, ShiftAddr(this, meta.offset), key_len);
    std::memcpy(payload, ShiftAddr(this, meta.GetPayOff()), pay_len);
    return true;
  }

  /**
   * @brief Get the end position of records for scanning and check it has been finished.
   *
   * @tparam kForward A flag for indicating forward or backward order.
   * @param[in] end_key A scan-end key.
   * @param[out] is_end A flag for indicating the last scan node.
   * @param[out] end_pos The end position of this scan operation.
   */
  template <bool kForward>
  void
  SearchEndPosition(  //
      const ScanKey<Key>& end_key,
      bool& is_end,
      int32_t& end_pos) const noexcept
  {
    if (!end_key) {
      if constexpr (kForward) {
        is_end = !sib_node_;
        end_pos = rec_num_;
      } else {
        is_end = leftmost_;
        end_pos = static_cast<int32_t>(rec_num_ == 0);
      }
      return;
    }

    const auto& [key, key_len, closed] = *end_key;
    if constexpr (kForward) {
      is_end = !sib_node_ || this->Include(key);
      end_pos = rec_num_;
    } else {
      is_end = leftmost_ || (rec_num_ > 0 && !kLess(key, GetKey(meta_arr_[0])));
      end_pos = 0;
    }
    if (is_end) {
      const auto [found, deleted, pos] = CheckUniqueness(key, key_len);
      if constexpr (kForward) {
        end_pos = pos + static_cast<int32_t>(found && !deleted && closed);
      } else {
        end_pos = pos + static_cast<int32_t>(found && !closed);
      }
    }
  }

  /*##########################################################################*
   * Public write utilities
   *##########################################################################*/

  /**
   * @brief Insert a given key/payload pair.
   *
   * @param[in] pos A position where a new record is inserted.
   * @param[in] found A flag for indicating the same (deleted) key is found.
   * @param[in] key A target key to be written.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload to be written.
   * @param[in] pay_len The length of a target payload.
   * @param[in,out] six_grd The SIX-lock guard of this node, which is released
   * if a record is written and retained if this node should be split before
   * inserting a record.
   * @note This node is not modified if `six_grd` is retained.
   */
  void
  Insert(  //
      int32_t pos,
      bool found,
      const Key& key,
      const size_t key_len,
      const void* const payload,
      const size_t pay_len,
      SIXGuard& six_grd)
  {
    if (found && ReuseRecord(pos, key, key_len, payload, pay_len, six_grd)) return;

    const auto total_len = key_len + pay_len + kMetaSize;
    if (!this->HasSpace(total_len)) return;
    if (this->CleanUpIfNeeded(total_len, six_grd)) {
      this->LinearSearch(key, pos, found);  // deleted records have been removed
      if (found) {
        // the lowest record is retained even if deleted
        ReuseRecord(pos, key, key_len, payload, pay_len, six_grd);
        assert(!six_grd);
        return;
      }
    }
    assert(!found);  // reuse failure implies no contiguous space, i.e., clean-up
    this->InsertRecord(pos, key, key_len, payload, pay_len, six_grd);
  }

  /**
   * @brief Update the payload of a given position.
   *
   * @tparam Payload A payload class.
   * @tparam T A class of a given payload or delta.
   * @tparam Buf A payload buffer class (i.e., `BTree::PayloadBuf`).
   * @param[in] pos A position where a target record is.
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload or delta.
   * @param[in] pay_len The length of a target payload or delta.
   * @param[out] old A buffer for storing a previous payload (ignored if nullptr).
   * @param[in] merger A function for merging payloads.
   * @param[in,out] six_grd The SIX-lock guard of this node, which is released
   * if the payload is updated and retained if this node should be split before
   * updating.
   * @note This node is not modified if `six_grd` is retained.
   */
  template <class Payload, class T, class Buf>
  void
  Update(  //
      const int32_t pos,
      [[maybe_unused]] const Key& key,
      [[maybe_unused]] const size_t key_len,
      const T& payload,
      const size_t pay_len,
      Buf* const old,
      Merger<Payload, T> merger,
      SIXGuard& six_grd)
  {
    constexpr uint32_t kMaxPaySize = MaxSize<Payload, kMaxVarPaySize>();

    const void* src = GetSrcAddr(payload);
    size_t len = pay_len;
    if (merger) {
      alignas(alignof(WOPtr<Payload>)) thread_local std::byte tls_old[kMaxPaySize];
      alignas(alignof(WOPtr<Payload>)) thread_local std::byte tls_new[kMaxPaySize];
      void* cur;
      uint32_t cur_len;
      uint32_t* len_ptr;
      if (old) {
        cur = &(old->data[0]);
        len_ptr = &old->len;
      } else {
        cur = &tls_old[0];
        len_ptr = &cur_len;
      }
      *len_ptr = ReadPayload(pos, cur, kMaxPaySize);
      len = merger(std::bit_cast<const WOPtr<Payload>*>(cur), *len_ptr,
                   static_cast<const WOPtr<T>*>(src), pay_len,
                   std::bit_cast<WOPtr<Payload>*>(&tls_new[0]));
      assert(len <= kMaxPaySize);
      src = &tls_new[0];
    } else {
      assert((std::is_same_v<T, Payload>));  // a delta requires a merger
      CopyOldPayload(pos, old);
    }

    if constexpr (IsVarLenData<Payload>()) {
      Replace(pos, key, key_len, src, len, six_grd);
    } else {
      assert(len == sizeof(Payload));
      auto x_grd = six_grd.UpgradeToX();
      std::memcpy(ShiftAddr(this, meta_arr_[pos].GetPayOff()), src, len);
    }
  }

  /**
   * @brief Delete a record logically using a given position.
   *
   * @param[in] pos A position where a target record is.
   * @param[in] min_node_size The size threshold for invoking a merge-operation.
   * @param[in,out] six_grd The SIX-lock guard of this node, which is retained if
   * this node should be merged (i.e., its usage is less than `min_node_size`
   * or it becomes almost empty) and released otherwise.
   */
  void
  Delete(  //
      const int32_t pos,
      const size_t min_node_size,
      SIXGuard& six_grd) noexcept
  {
    auto& meta = meta_arr_[pos];
    auto x_grd = six_grd.UpgradeToX();
    meta.deleted = true;
    usage_ -= pos > 0 ? meta.rec_len + kMetaSize : 0;
    VerIncrement<kInsDelMask>(x_grd);
    if (this->Usage() < min_node_size || IsAlmostEmpty()) {
      six_grd = x_grd.DowngradeToSIX();
    }
  }

  /*##########################################################################*
   * Public bulkload utilities
   *##########################################################################*/

  /**
   * @brief Bulkload records into this node.
   *
   * This function verifies each entry before storing it, so invalid entries
   * are detected without scanning all the entries in advance.
   *
   * @tparam BulkIter An iterator class of entries.
   * @param[in,out] iter The begin position of target records.
   * @param[in] iter_end The end position of target records.
   * @param[in] fill_factor The ratio of records to the capacity of this node.
   * @param[in] has_prev A flag for indicating that the entry just before
   * `iter` exists and must be compared with the first entry.
   * @throws std::invalid_argument if the entries have invalid key/payload
   * lengths or are not sorted without duplicates.
   */
  template <class BulkIter>
  void
  Bulkload(  //
      BulkIter& iter,
      const BulkIter& iter_end,
      const double fill_factor,
      const bool has_prev)
  {
    using Entry = std::iter_value_t<BulkIter>;
    using Payload = std::tuple_element_t<1, Entry>;

    const auto begin = iter;
    this->BulkloadImpl(iter, iter_end, fill_factor, [&](const BulkIter& it) {
      const auto [key, payload, key_len, pay_len] = ParseEntry(*it);
      VerifyKeyLength<Key, kMaxVarKeySize>(key_len);
      VerifyPayloadLength<Payload, kMaxVarPaySize>(pay_len);
      if ((has_prev || it != begin) && !kLess(ParseKey(*std::prev(it)).first, key)) [[unlikely]] {
        throw std::invalid_argument{"Bulkload entries must be sorted without duplicates."};
      }
    });
  }

 private:
  /*##########################################################################*
   * Internal write utilities
   *##########################################################################*/

  /**
   * @brief Replace a payload with another one that may have a different length.
   *
   * @param[in] pos A position where a target record is.
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload to be written.
   * @param[in] pay_len The length of a target payload.
   * @param[in,out] six_grd The SIX-lock guard of this node, which is released
   * if the payload is replaced and retained if this node should be split before
   * replacing.
   * @note This node is not modified if `six_grd` is retained.
   */
  void
  Replace(  //
      int32_t pos,
      const Key& key,
      const size_t key_len,
      const void* const payload,
      const size_t pay_len,
      SIXGuard& six_grd)
  {
    if (ReuseRecord(pos, key, key_len, payload, pay_len, six_grd)) return;
    if (!this->HasSpace(key_len + pay_len + kMetaSize)) return;

    bool found;
    this->CleanUp(six_grd);
    this->LinearSearch(key, pos, found);  // deleted records have been removed
    if (found) {
      // the lowest record is retained even if deleted
      ReuseRecord(pos, key, key_len, payload, pay_len, six_grd);
    } else {
      this->InsertRecord(pos, key, key_len, payload, pay_len, six_grd);
    }
    assert(!six_grd);
  }

  /**
   * @brief Reuse a deleted record for writing a given payload.
   *
   * @param[in] pos A position where a deleted record is.
   * @param[in] key A target key.
   * @param[in] key_len The length of a target key.
   * @param[in] payload A target payload to be written.
   * @param[in] pay_len The length of a target payload.
   * @param[in,out] six_grd The SIX-lock guard of this node, which is released
   * if a payload is written.
   * @retval true if a payload is written.
   * @retval false if this node does not have enough contiguous space.
   * @note This node is not modified if this function returns false.
   */
  auto
  ReuseRecord(  //
      const int32_t pos,
      const Key& key,
      const size_t key_len,
      const void* const payload,
      const size_t pay_len,
      SIXGuard& six_grd) noexcept  //
      -> bool
  {
    auto& meta = meta_arr_[pos];
    const bool deleted = meta.deleted;
    const uint32_t old_len = meta.rec_len;
    const uint32_t rec_len = key_len + pay_len;
    XGuard x_grd;
    if (pay_len <= meta.GetPayLen()) {  // overwrite in place
      x_grd = six_grd.UpgradeToX();
      std::memcpy(ShiftAddr(this, meta.GetPayOff()), payload, pay_len);
      meta = Metadata{meta.offset, key_len, rec_len};
    } else if (kHeaderSize + kMetaSize * rec_num_ + rec_len <= offset_) {
      x_grd = six_grd.UpgradeToX();
      offset_ -= rec_len;  // move the record to the free space
      std::memcpy(ShiftAddr(this, offset_), GetSrcAddr(key), key_len);
      std::memcpy(ShiftAddr(this, offset_ + key_len), payload, pay_len);
      meta = Metadata{offset_, key_len, rec_len};
    } else {
      return false;
    }

    usage_ += rec_len;
    if (deleted && pos > 0) {
      usage_ += kMetaSize;
    } else {
      usage_ -= old_len;
    }
    VerIncrement<kInsDelMask>(x_grd);
    return true;
  }
};

}  // namespace dbgroup::index::b_tree::component

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_LEAF_NODE_HPP_
