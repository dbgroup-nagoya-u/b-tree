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
#include <cstdint>

// our libraries
#include <dbgroup/constants.hpp>
#include <dbgroup/index/utility.hpp>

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

/// @brief The maximum size of a region to be prefetched from the head of each
/// node.
constexpr uint32_t kMaxPrefetchSize = (B_TREE_MAX_PREFETCH_SIZE);

/// @brief The maximum page size of nodes to be prefetched.
/// @note Prefetching only the head of a larger page wastes memory bandwidth
/// because most of its metadata is out of the prefetched region.
constexpr uint32_t kMaxPrefetchPageSize = (B_TREE_MAX_PREFETCH_PAGE_SIZE);

/// @brief The initial capacity of a node stack.
constexpr uint32_t kInitialHeight = 8;

/*############################################################################*
 * Global utilities
 *############################################################################*/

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
  return page_size - kHeaderSize - static_cast<uint32_t>(MaxSize<Key, kMaxVarKeySize>());
}

}  // namespace dbgroup::index::b_tree::component

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_COMMON_HPP_
