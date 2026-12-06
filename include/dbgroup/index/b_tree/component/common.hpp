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

#ifndef B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_COMMON_HPP_
#define B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_COMMON_HPP_

// C++ standard libraries
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>

// our libraries
#include <dbgroup/constants.hpp>
#include <dbgroup/index/utility.hpp>
#include <dbgroup/memory/utility.hpp>

// local sources
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index::b_tree::component
{
/*############################################################################*
 * Internal constants
 *############################################################################*/

/// @brief The size of record metadata.
constexpr uint32_t kMetaSize = kWordSize;

/// @brief The size of pointers.
constexpr uint32_t kPtrSize = kWordSize;

/// @brief The length of node header.
constexpr uint32_t kHeaderSize = 32;

/// @brief The minimum number of records in each node constructed by bulkloading.
/// @note This guarantees that each upper level has fewer nodes than its lower
/// level regardless of fill factors.
constexpr uint32_t kMinBulkRecNum = 2;

/// @brief The initial capacity of a node stack.
constexpr uint32_t kInitialHeight = 8;

/*############################################################################*
 * Global utilities
 *############################################################################*/

/**
 * @tparam T A target key class.
 * @return The maximum size for storing a given key class.
 */
template <class T>
constexpr auto
MaxKeySize() noexcept  //
    -> uint32_t
{
  return IsVarLenData<T>() ? kMaxVarKeySize : sizeof(T);
}

/**
 * @tparam T A target payload class.
 * @return The maximum size for storing a given payload class.
 */
template <class T>
constexpr auto
MaxPaySize() noexcept  //
    -> uint32_t
{
  return IsVarLenData<T>() ? kMaxVarPaySize : sizeof(T);
}

/**
 * @tparam Key A target key class.
 * @param page_size The page size for each node.
 * @return The capacity of a node for bulkloading records.
 * @note The capacity excludes the space for a header and a highest key.
 */
template <class Key>
constexpr auto
GetBulkCapacity(                        //
    const uint32_t page_size) noexcept  //
    -> uint32_t
{
  return page_size - kHeaderSize - MaxKeySize<Key>();
}

/**
 * @brief Throw `std::invalid_argument` with a given message.
 *
 * @param msg An error message.
 * @throws std::invalid_argument Always.
 * @note This function is not inlined so that callers keep only comparisons
 * and branches in their hot paths, which promotes inlining verifiers.
 */
[[noreturn]] [[gnu::cold]] [[gnu::noinline]] inline void
ThrowInvalidArgument(  //
    const char* msg)
{
  throw std::invalid_argument{msg};
}

/*############################################################################*
 * Global verifiers
 *############################################################################*/

/**
 * @brief Check whether a given key length is valid.
 *
 * Variable-length keys must have from one to `kMaxVarKeySize` bytes, and
 * fixed-length keys must have just `sizeof(Key)` bytes.
 *
 * @tparam Key A class of keys.
 * @param key_len The length of a target key.
 * @throws std::invalid_argument if the key length is invalid.
 */
template <class Key>
void
VerifyKeyLength(  //
    const size_t key_len)
{
  if constexpr (IsVarLenData<Key>()) {
    if (key_len == 0 || key_len > kMaxVarKeySize) [[unlikely]] {
      ThrowInvalidArgument("The key length must be in [1, kMaxVarKeySize].");
    }
  } else {
    if (key_len != sizeof(Key)) [[unlikely]] {
      ThrowInvalidArgument("The key length must be equal to sizeof(Key).");
    }
  }
}

/**
 * @brief Check whether a given payload length is valid.
 *
 * Variable-length payloads must have at most `kMaxVarPaySize` bytes, and
 * fixed-length payloads must have just `sizeof(Payload)` bytes.
 *
 * @tparam Payload A class of payloads.
 * @param pay_len The length of a target payload.
 * @throws std::invalid_argument if the payload length is invalid.
 */
template <class Payload>
void
VerifyPayloadLength(  //
    const size_t pay_len)
{
  if constexpr (IsVarLenData<Payload>()) {
    if (pay_len > kMaxVarPaySize) [[unlikely]] {
      ThrowInvalidArgument("The payload length must be in [0, kMaxVarPaySize].");
    }
  } else {
    if (pay_len != sizeof(Payload)) [[unlikely]] {
      ThrowInvalidArgument("The payload length must be equal to sizeof(Payload).");
    }
  }
}

}  // namespace dbgroup::index::b_tree::component

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_COMMON_HPP_
