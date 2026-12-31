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

#ifndef B_TREE_DBGROUP_INDEX_B_TREE_UTILITY_HPP_
#define B_TREE_DBGROUP_INDEX_B_TREE_UTILITY_HPP_

// C++ standard libraries
#include <cstddef>
#include <cstdint>
#include <limits>

namespace dbgroup::index::b_tree
{
/*############################################################################*
 * Global constants
 *############################################################################*/

/// @brief The default page size of each node.
constexpr size_t kDefaultPageSize = 1024;

/// @brief The default ratio of the size threshold for invoking a
/// merge-operation to page sizes.
constexpr double kDefaultMinNodeSizeRatio = 0.125;

/// @brief The default ratio of the maximum size of merged nodes to page sizes.
constexpr double kDefaultMaxMergedSizeRatio = 0.5;

/// @brief The default fill factor of leaf nodes for bulkloading.
constexpr double kDefaultLeafFillFactor = 0.9;

/// @brief The default fill factor of inner nodes for bulkloading.
constexpr double kDefaultInnerFillFactor = 0.9;

/// @brief The default time interval for garbage collection [ms].
constexpr size_t kDefaultGCTime = 100;

/// @brief The default number of worker threads for garbage collection.
constexpr size_t kDefaultGCThreadNum = 1;

/// @brief The default total size of leaf nodes that scans copy again before
/// falling back to shared locks.
constexpr size_t kDefaultScanRetrySize = 64UL * 1024;

/// @brief The number of retries for disabling fallback to shared locks.
constexpr size_t kNoFallback = std::numeric_limits<size_t>::max();

/// @brief A bit mask for using all bits.
constexpr uint32_t kNoMask = ~0U;

/// @brief A bit mask for extracting insert/delete versions.
constexpr uint32_t kInsDelMask = 0xFFFF'FC00U;

/// @brief A bit mask for extracting SMO versions.
constexpr uint32_t kSMOMask = 0xFFF0'0000U;

/*############################################################################*
 * Tuning parameters for B+trees
 *############################################################################*/

/// @brief The maximum size of variable-length keys.
constexpr size_t kMaxVarKeySize = (B_TREE_MAX_VARLEN_KEY_SIZE);

/// @brief The maximum size of variable-length payloads.
constexpr size_t kMaxVarPaySize = (B_TREE_MAX_VARLEN_PAYLOAD_SIZE);

}  // namespace dbgroup::index::b_tree

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_UTILITY_HPP_
