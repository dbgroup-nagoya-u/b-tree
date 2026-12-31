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

#ifndef B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_TRAVERSAL_HPP_
#define B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_TRAVERSAL_HPP_

// C++ standard libraries
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>

// our libraries
#include <dbgroup/constants.hpp>
#include <dbgroup/lock/utility.hpp>

// local sources
#include "dbgroup/index/b_tree/component/inner_node.hpp"
#include "dbgroup/index/b_tree/component/node_header.hpp"
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index::b_tree::component
{
/*############################################################################*
 * Global utilities for traversal
 *############################################################################*/

/**
 * @brief Search a target node horizontally.
 *
 * @tparam Key A target key class.
 * @tparam Comp A comparator class for keys.
 * @tparam Lock A lock class for concurrency controls.
 * @param[in,out] node A target node.
 * @param[in,out] grd The guard instance of a target node.
 * @param[in] key A search key.
 * @param[in] reverse A flag for searching in reverse order.
 * @retval true if a container node has been found.
 * @retval false otherwise.
 */
template <class Key,  //
          class Comp,
          ::dbgroup::lock::OptimisticallyLockable Lock>
[[nodiscard]]
auto
SearchHorizontally(  //
    NodeHeader<Key, Comp, Lock>*& node,
    typename Lock::OptGuard& grd,
    const std::type_identity_t<Key>& key,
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
 * @tparam Key A target key class.
 * @tparam Comp A comparator class for keys.
 * @tparam Lock A lock class for concurrency controls.
 * @param[in] root The root node of a tree.
 * @param[in,out] stack A stack of traversed nodes.
 * @param[in] key A search key.
 * @param[in] key_len The length of a search key.
 * @param[in] level The bottom level of search space.
 * @retval 1st: A node if the appropriate target is found.
 * @retval 1st: `nullptr` otherwise.
 * @retval 2nd: The lock guard of a found node.
 * @note `nullptr` is returned only when the stack is empty; the root has been
 * removed by a concurrent merge.
 */
template <class Key,  //
          class Comp,
          ::dbgroup::lock::OptimisticallyLockable Lock>
[[nodiscard]]
auto
SearchNode(  //
    const std::atomic<NodeHeader<Key, Comp, Lock>*>& root,
    std::vector<NodeHeader<Key, Comp, Lock>*>& stack,
    const std::type_identity_t<Key>& key,
    const size_t key_len,
    const uint32_t level = 0)  //
    -> std::pair<NodeHeader<Key, Comp, Lock>*, typename Lock::OptGuard>
{
  using Header = NodeHeader<Key, Comp, Lock>;
  using OptGuard = typename Lock::OptGuard;

  Header* node;
  while (true) {
    if (stack.empty()) {
      node = root.load(kAcquire);
      if (node->Level() < level) return {nullptr, OptGuard{}};
    } else {
      node = stack.back();
      stack.pop_back();
    }
    while (true) {
      Header* child{};
      auto grd = node->GetGuard();
      while (true) {
        if (!SearchHorizontally(node, grd, key)) goto out;
        if (node->Level() == level) return {node, std::move(grd)};

        child = static_cast<InnerNode<Key, Comp, Lock>*>(node)->SearchChild(key, key_len);
        if (grd.VerifyVersion(kInsDelMask)) break;
      }
      node->PrefetchChild(child);
      stack.emplace_back(std::exchange(node, child));
    }
  out:;  // the current node has been removed or too old, so retry
  }
}

}  // namespace dbgroup::index::b_tree::component

#endif  // B_TREE_DBGROUP_INDEX_B_TREE_COMPONENT_TRAVERSAL_HPP_
