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

// the corresponding header
#include "dbgroup/index/b_tree/b_tree.hpp"

// C++ standard libraries
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

// external libraries
#include <gtest/gtest.h>

// our libraries
#include <dbgroup/index/bulkload.hpp>
#include <dbgroup/index/utility.hpp>  // IWYU pragma: keep (specializes IsVarLenData)
#include <dbgroup/lock/omcs_lock.hpp>
#include <dbgroup/memory/epoch_based_gc.hpp>

// local sources
#include "dbgroup/index/b_tree/component/common.hpp"
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index
{
/**
 * @brief Treat C strings as variable-length keys in this test.
 *
 * @retval true always.
 */
template <>
constexpr auto
IsVarLenData<char*>() noexcept  //
    -> bool
{
  return true;
}

namespace b_tree::test
{
/*############################################################################*
 * Global classes
 *############################################################################*/

/**
 * @brief A comparator for C strings.
 *
 */
struct VarComp {
  auto
  operator()(  //
      const char* const a,
      const char* const b) const noexcept  //
      -> bool
  {
    return std::strcmp(a, b) < 0;
  }
};

/**
 * @brief A payload class that is too large for small pages.
 *
 */
struct LargePayload {
  /// @brief The size of this payload.
  static constexpr size_t kSize = 200;

  /// @brief An actual payload.
  std::array<std::byte, kSize> data{};
};

/*############################################################################*
 * Global constants
 *############################################################################*/

/// @brief The number of records for tests over multiple nodes.
constexpr size_t kRecNum = 10000;

/// @brief The number of records stored in a single leaf node.
constexpr size_t kSmallRecNum = 100;

/// @brief A key in the middle of `kSmallRecNum` records.
constexpr uint64_t kMidKey = kSmallRecNum / 2;

/// @brief The length of fixed-length keys and payloads.
constexpr size_t kLen = sizeof(uint64_t);

/// @brief The memory usage of a record with a fixed-length key and payload.
constexpr size_t kFixRecUsage = 2 * kLen + component::kMetaSize;

/// @brief The page size for testing small nodes.
constexpr size_t kSmallPageSize = 512;

/// @brief The page size for testing builders.
constexpr size_t kPageSize = 1024;

/// @brief The size threshold for invoking a merge-operation in builder tests.
constexpr size_t kMinNodeSize = kPageSize / 8;

/// @brief The maximum size of merged nodes in builder tests.
constexpr size_t kMaxMergedSize = kPageSize / 4;

/// @brief The length of variable-length payloads written at first.
constexpr size_t kVarPayLen = 8;

/// @brief The number of threads for multi-threaded bulkloading.
constexpr size_t kBulkThreadNum = 4;

/// @brief The number of entries for each thread to use all the given threads.
constexpr size_t kMinEntriesPerThread = 1;

/*############################################################################*
 * Global type aliases
 *############################################################################*/

/// @brief A garbage collector for B+trees.
using GC = ::dbgroup::memory::EpochBasedGC<>;

/// @brief A lock class for B+trees.
using Lock = ::dbgroup::lock::OMCSLock;

/// @brief A B+tree with fixed-length keys and payloads.
using Index = BTree<uint64_t, uint64_t>;

/// @brief A wrapper of `Index` for fixed-length payloads.
using FixLenIndex = BTreeFixLen<uint64_t, uint64_t>;

/// @brief A B+tree with `uint32_t` deltas.
using DeltaIndex = BTree<uint64_t, uint64_t, std::less<>, GC, Lock, uint32_t>;

/// @brief A wrapper of `DeltaIndex` for fixed-length payloads.
using FixLenDeltaIndex = BTreeFixLen<uint64_t, uint64_t, std::less<>, GC, Lock, uint32_t>;

/// @brief A B+tree with variable-length payloads.
using VarPayIndex = BTree<uint64_t, std::byte*>;

/// @brief A B+tree with variable-length payloads and `uint32_t` deltas.
using VarDeltaIndex = BTree<uint64_t, std::byte*, std::less<>, GC, Lock, uint32_t>;

/// @brief A B+tree with variable-length keys.
using VarKeyIndex = BTree<char*, uint64_t, VarComp>;

/// @brief A B+tree with large payloads.
using LargePayIndex = BTree<uint64_t, LargePayload>;

/// @brief An entry for bulkloading fixed-length keys and payloads.
using Entry = std::tuple<uint64_t, uint64_t>;

/*############################################################################*
 * Global utilities
 *############################################################################*/

/**
 * @brief Add a payload to a current payload.
 *
 * @param old_pay A current payload.
 * @param delta A payload to be added.
 * @param out_pay A buffer for a merged payload.
 * @return The length of the merged payload.
 */
auto
AddMerger(  //
    const uint64_t* old_pay,
    size_t /*old_len*/,
    const uint64_t* delta,
    size_t /*delta_len*/,
    uint64_t* out_pay)  //
    -> size_t
{
  *out_pay = *old_pay + *delta;
  return sizeof(uint64_t);
}

/**
 * @brief Add a delta to a current payload.
 *
 * @param old_pay A current payload.
 * @param delta A delta to be added.
 * @param out_pay A buffer for a merged payload.
 * @return The length of the merged payload.
 */
auto
AddDeltaMerger(  //
    const uint64_t* old_pay,
    size_t /*old_len*/,
    const uint32_t* delta,
    size_t /*delta_len*/,
    uint64_t* out_pay)  //
    -> size_t
{
  *out_pay = *old_pay + *delta;
  return sizeof(uint64_t);
}

/**
 * @brief Append a delta to a current variable-length payload.
 *
 * @tparam T A class of deltas.
 * @param old_pay A current payload.
 * @param old_len The length of the current payload.
 * @param delta A delta to be appended.
 * @param delta_len The length of the delta.
 * @param out_pay A buffer for a merged payload.
 * @return The length of the merged payload.
 */
template <class T>
auto
AppendMerger(  //
    const std::byte* old_pay,
    const size_t old_len,
    const T* delta,
    const size_t delta_len,
    std::byte* out_pay)  //
    -> size_t
{
  std::memcpy(out_pay, old_pay, old_len);
  std::memcpy(out_pay + old_len, delta, delta_len);
  return old_len + delta_len;
}

/**
 * @param len The length of a payload.
 * @param seed A seed value for payload contents.
 * @return A payload with a given length.
 */
auto
MakeVarPayload(  //
    const size_t len,
    const size_t seed)  //
    -> std::vector<std::byte>
{
  std::vector<std::byte> payload(len);
  for (size_t i = 0; i < len; ++i) {
    payload[i] = static_cast<std::byte>(seed + i);
  }
  return payload;
}

/**
 * @param index A target index.
 * @param key A target key.
 * @return The payload of a given key if it exists.
 */
template <class T>
auto
ReadFix(  //
    T& index,
    const uint64_t key)  //
    -> std::optional<uint64_t>
{
  typename T::PayloadBuf buf{};
  if (!index.Read(key, kLen, &buf)) return std::nullopt;
  return buf.Get();
}

/**
 * @param index A target index.
 * @param key A target key.
 * @return The payload of a given key if it exists.
 */
template <class T>
auto
ReadVar(  //
    T& index,
    const uint64_t key)  //
    -> std::optional<std::vector<std::byte>>
{
  typename T::PayloadBuf buf{};
  if (!index.Read(key, kLen, &buf)) return std::nullopt;
  const auto payload = std::span{buf.data}.first(buf.len);
  return std::vector<std::byte>(payload.begin(), payload.end());
}

/**
 * @brief Bulkload entries with all the given threads.
 *
 * @param index A target index.
 * @param entries All entries for bulkload.
 * @param thread_num The number of threads used for bulkload.
 */
template <class T>
void
BulkloadWithThreads(  //
    T& index,
    const std::vector<Entry>& entries,
    const size_t thread_num)
{
  index.Bulkload(entries, thread_num, kDefaultLeafFillFactor, kDefaultInnerFillFactor,
                 kMinEntriesPerThread);
}

/**
 * @param n The number of entries.
 * @return Sorted entries whose payloads are equal to their keys.
 */
auto
MakeEntries(         //
    const size_t n)  //
    -> std::vector<Entry>
{
  std::vector<Entry> entries{};
  entries.reserve(n);
  for (uint64_t key = 0; key < n; ++key) {
    entries.emplace_back(key, key);
  }
  return entries;
}

/**
 * @brief Check that an index has just the records given by `MakeEntries`.
 *
 * @param index A target index.
 * @param n The number of records.
 */
template <class T>
void
VerifyRecords(  //
    T& index,
    const size_t n)
{
  uint64_t expected = 0;
  for (auto iter = index.Scan(); iter; ++iter, ++expected) {
    const auto [key, payload] = *iter;
    ASSERT_EQ(key, expected);
    ASSERT_EQ(payload, expected);
  }
  EXPECT_EQ(expected, n);
}

/*############################################################################*
 * Test definitions: construction
 *############################################################################*/

TEST(BTreeBuilderTest, BuiltIndexesWithAllParametersStoreRecords)
{
  auto index = Index::Builder{}
                   .SetPageSize(kPageSize)
                   .SetGCInterval(1)
                   .SetGCThreadNum(2)
                   .SetMinNodeSize(kMinNodeSize)
                   .SetMaxMergedSize(kMaxMergedSize)
                   .Build();
  ASSERT_TRUE(index);

  // insert and delete records to invoke splitting and merging nodes
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_TRUE(index->Insert(key, kLen, key, kLen));
  }
  for (uint64_t key = 0; key < kRecNum; key += 2) {
    EXPECT_TRUE(index->Delete(key, kLen));
  }
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_EQ(ReadFix(*index, key).has_value(), key % 2 == 1);
  }
}

TEST(BTreeBuilderTest, BuiltFixLenIndexesStoreRecords)
{
  auto index = FixLenIndex::Builder{}.SetPageSize(kPageSize).SetGCInterval(1).Build();
  static_assert(std::is_same_v<decltype(index), std::unique_ptr<FixLenIndex>>);
  ASSERT_TRUE(index);
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_FALSE(index->Insert(key, key));
  }
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_EQ(index->Read(key), key);
  }
}

TEST(BTreeBuilderTest, BuiltIndexesShareGivenGC)
{
  auto gc = std::make_shared<GC>(1);
  std::unique_ptr<Index> index_a{};
  std::unique_ptr<Index> index_b{};
  {
    auto builder = Index::Builder{}.SetGCInterval(0).SetGC(gc);  // the interval is ignored
    index_a = builder.Build();
    index_b = builder.Build();
  }
  EXPECT_EQ(gc.use_count(), 3);
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_TRUE(index_a->Insert(key, kLen, key, kLen));
    EXPECT_TRUE(index_b->Insert(key, kLen, ~key, kLen));
  }

  // the GC outlives an index sharing it
  index_a.reset();
  EXPECT_EQ(gc.use_count(), 2);
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_EQ(ReadFix(*index_b, key), ~key);
    EXPECT_TRUE(index_b->Delete(key, kLen));
  }
}

TEST(BTreeBuilderTest, ConstructorsAcceptSharedGC)
{
  auto gc = std::make_shared<GC>(1);
  Index index{gc, kSmallPageSize};
  EXPECT_EQ(gc.use_count(), 2);
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_TRUE(index.Insert(key, kLen, key, kLen));
  }
  VerifyRecords(index, kRecNum);
}

TEST(BTreeBuilderTest, NullGCThrowsException)
{
  EXPECT_THROW(std::ignore = std::make_unique<Index>(std::shared_ptr<GC>{}), std::invalid_argument);
}

TEST(BTreeBuilderTest, InvalidPageSizesThrowExceptions)
{
  for (const size_t page_size : {256UL, 1000UL, 4097UL, 128UL * 1024UL}) {
    EXPECT_THROW(std::ignore = Index::Builder{}.SetPageSize(page_size).Build(),
                 std::invalid_argument)
        << "page size: " << page_size;
  }

  // the maximum record size must be at most a third of a page
  EXPECT_THROW(std::ignore = LargePayIndex::Builder{}.SetPageSize(kSmallPageSize).Build(),
               std::invalid_argument);
  EXPECT_NO_THROW(std::ignore = LargePayIndex::Builder{}.Build());
}

TEST(BTreeBuilderTest, InvalidNodeSizesThrowExceptions)
{
  EXPECT_THROW(
      std::ignore = Index::Builder{}.SetPageSize(kPageSize).SetMaxMergedSize(kPageSize + 1).Build(),
      std::invalid_argument);
  EXPECT_THROW(std::ignore = Index::Builder{}  //
                                 .SetPageSize(kPageSize)
                                 .SetMinNodeSize(kMaxMergedSize + 1)
                                 .SetMaxMergedSize(kMaxMergedSize)
                                 .Build(),
               std::invalid_argument);
  EXPECT_NO_THROW(std::ignore = Index::Builder{}  //
                                    .SetPageSize(kPageSize)
                                    .SetMinNodeSize(kPageSize)
                                    .SetMaxMergedSize(kPageSize)
                                    .Build());
}

/*############################################################################*
 * Test definitions: key and payload lengths
 *############################################################################*/

TEST(BTreeLengthTest, InvalidFixedLengthsThrowExceptions)
{
  Index index{};
  constexpr uint64_t kKey = 1;
  constexpr size_t kShortLen = sizeof(uint32_t);
  EXPECT_THROW(index.Write(kKey, kShortLen, kKey, kLen), std::invalid_argument);
  EXPECT_THROW(index.Write(kKey, kLen, kKey, kShortLen), std::invalid_argument);
  EXPECT_THROW(std::ignore = index.Read(kKey, kShortLen, nullptr), std::invalid_argument);
  EXPECT_THROW(std::ignore = index.Delete(kKey, kShortLen), std::invalid_argument);
  EXPECT_THROW(std::ignore = index.Scan(std::make_tuple(kKey, kShortLen, true)),
               std::invalid_argument);
  EXPECT_THROW(
      std::ignore = index.ScanBackward(std::nullopt, std::make_tuple(kKey, kShortLen, true)),
      std::invalid_argument);
  EXPECT_FALSE(ReadFix(index, kKey));  // nothing has been written
}

TEST(BTreeLengthTest, InvalidVariableLengthKeysThrowExceptions)
{
  VarKeyIndex index{};
  std::string key(kMaxVarKeySize + 1, 'a');
  EXPECT_THROW(index.Write(key.data(), 0, 1UL, kLen), std::invalid_argument);
  EXPECT_THROW(index.Write(key.data(), kMaxVarKeySize + 1, 1UL, kLen), std::invalid_argument);

  // the longest key is accepted
  key.resize(kMaxVarKeySize - 1);  // keep space for the terminator
  EXPECT_TRUE(index.Insert(key.data(), kMaxVarKeySize, 1UL, kLen));
  EXPECT_TRUE(index.Read(key.data(), kMaxVarKeySize, nullptr));
}

TEST(BTreeLengthTest, InvalidVariableLengthPayloadsThrowExceptions)
{
  VarPayIndex index{};
  constexpr uint64_t kKey = 1;
  auto payload = MakeVarPayload(kMaxVarPaySize + 1, 0);
  EXPECT_THROW(index.Write(kKey, kLen, payload.data(), kMaxVarPaySize + 1), std::invalid_argument);

  // the longest and empty payloads are accepted
  EXPECT_TRUE(index.Insert(kKey, kLen, payload.data(), kMaxVarPaySize));
  payload.resize(kMaxVarPaySize);
  EXPECT_EQ(ReadVar(index, kKey), payload);
  EXPECT_TRUE(index.Update(kKey, kLen, payload.data(), 0));
  EXPECT_EQ(ReadVar(index, kKey), std::vector<std::byte>{});
}

/*############################################################################*
 * Test definitions: memory usage
 *############################################################################*/

TEST(BTreeMemoryUsageTest, EmptyIndexUsesOnlyRootNode)
{
  const Index index{};
  const auto [used, allocated] = index.MemoryUsage();
  EXPECT_EQ(allocated, kDefaultPageSize);
  EXPECT_GT(used, 0UL);
  EXPECT_LE(used, allocated);
  EXPECT_EQ(index.MemoryUsageDetailed().size(), 1UL);
}

TEST(BTreeMemoryUsageTest, MemoryUsageIsSumOfEachLevel)
{
  Index index{};
  for (uint64_t key = 0; key < kRecNum; ++key) {
    index.Write(key, kLen, key, kLen);
  }

  const auto [used, allocated] = index.MemoryUsage();
  const auto& detailed = index.MemoryUsageDetailed();
  EXPECT_GT(detailed.size(), 1UL);
  size_t sum_used = 0;
  size_t sum_alloc = 0;
  for (const auto& [used_at, alloc_at] : detailed) {
    EXPECT_GT(used_at, 0UL);
    EXPECT_LE(used_at, alloc_at);
    EXPECT_EQ(alloc_at % kDefaultPageSize, 0UL);
    sum_used += used_at;
    sum_alloc += alloc_at;
  }
  EXPECT_EQ(used, sum_used);
  EXPECT_EQ(allocated, sum_alloc);
  EXPECT_GE(used, kRecNum * kFixRecUsage);
}

/*############################################################################*
 * Test definitions: reusing deleted records
 *############################################################################*/

TEST(BTreeDeletedRecordTest, RewritingDeletedKeysRestoresMemoryUsage)
{
  enum class Op : uint8_t { kWrite, kUpsert, kInsert };
  for (const auto op : {Op::kWrite, Op::kUpsert, Op::kInsert}) {
    Index index{};
    for (uint64_t key = 0; key < kSmallRecNum; ++key) {
      index.Write(key, kLen, key, kLen);
    }
    ASSERT_EQ(index.MemoryUsageDetailed().size(), 1UL);  // all the records are in a root leaf
    const auto used = index.MemoryUsage().first;

    // deleted records except for the lowest one are not counted in usage
    ASSERT_TRUE(index.Delete(kMidKey, kLen));
    EXPECT_EQ(index.MemoryUsage().first, used - kFixRecUsage);

    // a rewritten record reuses the deleted one and is counted again
    constexpr uint64_t kNewVal = ~kMidKey;
    switch (op) {
      case Op::kWrite:
        index.Write(kMidKey, kLen, kNewVal, kLen);
        break;
      case Op::kUpsert:
        EXPECT_FALSE(index.Upsert(kMidKey, kLen, kNewVal, kLen));
        break;
      case Op::kInsert:
        EXPECT_TRUE(index.Insert(kMidKey, kLen, kNewVal, kLen));
        break;
    }
    EXPECT_EQ(index.MemoryUsage().first, used);
    EXPECT_EQ(ReadFix(index, kMidKey), kNewVal);
  }
}

TEST(BTreeDeletedRecordTest, RewritingDeletedLowestKeyRestoresMemoryUsage)
{
  Index index{};
  for (uint64_t key = 0; key < kSmallRecNum; ++key) {
    index.Write(key, kLen, key, kLen);
  }
  const auto used = index.MemoryUsage().first;

  // the lowest record is retained even if deleted
  ASSERT_TRUE(index.Delete(0UL, kLen));
  EXPECT_EQ(index.MemoryUsage().first, used);
  EXPECT_FALSE(ReadFix(index, 0));

  EXPECT_TRUE(index.Insert(0UL, kLen, kMidKey, kLen));
  EXPECT_EQ(index.MemoryUsage().first, used);
  EXPECT_EQ(ReadFix(index, 0), kMidKey);
}

TEST(BTreeDeletedRecordTest, DeletedRecordsCanBeReusedWithLongerPayloads)
{
  constexpr size_t kLongLen = 2 * kVarPayLen;
  VarPayIndex index{};
  for (uint64_t key = 0; key < kSmallRecNum; ++key) {
    auto payload = MakeVarPayload(kVarPayLen, key);
    index.Write(key, kLen, payload.data(), payload.size());
  }
  ASSERT_EQ(index.MemoryUsageDetailed().size(), 1UL);  // all the records are in a root leaf
  const auto used = index.MemoryUsage().first;

  ASSERT_TRUE(index.Delete(kMidKey, kLen));
  auto payload = MakeVarPayload(kLongLen, 0);
  EXPECT_TRUE(index.Insert(kMidKey, kLen, payload.data(), payload.size()));
  EXPECT_EQ(index.MemoryUsage().first, used + kLongLen - kVarPayLen);
  EXPECT_EQ(ReadVar(index, kMidKey), payload);
}

/*############################################################################*
 * Test definitions: record merging
 *############################################################################*/

TEST(BTreeMergerTest, WritesWithMergersMergePayloads)
{
  Index index{};
  constexpr uint64_t kKey = 1;
  constexpr uint64_t kInitVal = 10;
  constexpr uint64_t kAddVal = 5;

  // a merger is not used for inserting a new record
  index.Write(kKey, kLen, kInitVal, kLen, &AddMerger);
  EXPECT_EQ(ReadFix(index, kKey), kInitVal);

  index.Write(kKey, kLen, kAddVal, kLen, &AddMerger);
  EXPECT_EQ(ReadFix(index, kKey), kInitVal + kAddVal);
}

TEST(BTreeMergerTest, UpsertWithMergersReturnsPreviousPayloads)
{
  Index index{};
  constexpr uint64_t kKey = 1;
  constexpr uint64_t kInitVal = 10;
  constexpr uint64_t kAddVal = 5;
  Index::PayloadBuf old{};
  EXPECT_FALSE(index.Upsert(kKey, kLen, kInitVal, kLen, &old, &AddMerger));
  EXPECT_TRUE(index.Upsert(kKey, kLen, kAddVal, kLen, &old, &AddMerger));
  EXPECT_EQ(old.Get(), kInitVal);
  EXPECT_EQ(ReadFix(index, kKey), kInitVal + kAddVal);
}

TEST(BTreeMergerTest, UpdatesWithMergersMergeOnlyExistingPayloads)
{
  Index index{};
  constexpr uint64_t kKey = 1;
  constexpr uint64_t kInitVal = 10;
  constexpr uint64_t kAddVal = 5;
  EXPECT_FALSE(index.Update(kKey, kLen, kAddVal, kLen, nullptr, &AddMerger));
  EXPECT_FALSE(ReadFix(index, kKey));

  EXPECT_TRUE(index.Insert(kKey, kLen, kInitVal, kLen));
  Index::PayloadBuf old{};
  EXPECT_TRUE(index.Update(kKey, kLen, kAddVal, kLen, &old, &AddMerger));
  EXPECT_EQ(old.Get(), kInitVal);
  EXPECT_EQ(ReadFix(index, kKey), kInitVal + kAddVal);
}

TEST(BTreeMergerTest, MergersAreAppliedToAllRecords)
{
  constexpr size_t kRoundNum = 3;
  Index index{};
  for (uint64_t key = 0; key < kRecNum; ++key) {
    index.Write(key, kLen, key, kLen, &AddMerger);
  }
  for (size_t i = 0; i < kRoundNum; ++i) {
    for (uint64_t key = 0; key < kRecNum; ++key) {
      index.Write(key, kLen, key, kLen, &AddMerger);
    }
  }
  for (uint64_t key = 0; key < kRecNum; ++key) {
    EXPECT_EQ(ReadFix(index, key), key * (kRoundNum + 1));
  }
}

TEST(BTreeMergerTest, MergersCanExtendVariableLengthPayloads)
{
  constexpr size_t kRoundNum = 3;
  static_assert(kVarPayLen * (kRoundNum + 1) <= kMaxVarPaySize);

  // extending payloads invokes splitting nodes during merging
  VarPayIndex index{};
  for (uint64_t key = 0; key < kRecNum; ++key) {
    auto payload = MakeVarPayload(kVarPayLen, key);
    EXPECT_TRUE(index.Insert(key, kLen, payload.data(), payload.size()));
  }
  const auto node_num = index.MemoryUsage().second / kDefaultPageSize;
  for (size_t i = 1; i <= kRoundNum; ++i) {
    for (uint64_t key = 0; key < kRecNum; ++key) {
      auto delta = MakeVarPayload(kVarPayLen, key + i);
      EXPECT_TRUE(
          index.Update(key, kLen, delta.data(), delta.size(), nullptr, &AppendMerger<std::byte>));
    }
  }
  EXPECT_GT(index.MemoryUsage().second / kDefaultPageSize, node_num);

  for (uint64_t key = 0; key < kRecNum; ++key) {
    std::vector<std::byte> expected{};
    for (size_t i = 0; i <= kRoundNum; ++i) {
      const auto& part = MakeVarPayload(kVarPayLen, key + i);
      expected.insert(expected.end(), part.begin(), part.end());
    }
    EXPECT_EQ(ReadVar(index, key), expected);
  }
}

/*############################################################################*
 * Test definitions: delta updates
 *############################################################################*/

TEST(BTreeDeltaTest, DeltasAreMergedIntoFixedLengthPayloads)
{
  DeltaIndex index{};
  constexpr uint64_t kKey = 1;
  constexpr uint64_t kInitVal = 10;
  constexpr uint32_t kDelta = 5;
  constexpr size_t kDeltaLen = sizeof(uint32_t);

  // a delta cannot create a new record
  EXPECT_FALSE(
      index.template Update<uint32_t>(kKey, kLen, kDelta, kDeltaLen, nullptr, &AddDeltaMerger));
  EXPECT_FALSE(ReadFix(index, kKey));

  EXPECT_TRUE(index.Insert(kKey, kLen, kInitVal, kLen));
  DeltaIndex::PayloadBuf old{};
  EXPECT_TRUE(
      index.template Update<uint32_t>(kKey, kLen, kDelta, kDeltaLen, &old, &AddDeltaMerger));
  EXPECT_EQ(old.Get(), kInitVal);
  EXPECT_EQ(ReadFix(index, kKey), kInitVal + kDelta);
}

TEST(BTreeDeltaTest, DeltasMustHaveTheLengthOfDeltaType)
{
  DeltaIndex index{};
  constexpr uint64_t kKey = 1;
  constexpr uint32_t kDelta = 5;
  EXPECT_TRUE(index.Insert(kKey, kLen, kKey, kLen));
  EXPECT_THROW(std::ignore = index.template Update<uint32_t>(kKey, kLen, kDelta, kLen, nullptr,
                                                             &AddDeltaMerger),
               std::invalid_argument);
  EXPECT_EQ(ReadFix(index, kKey), kKey);
}

TEST(BTreeDeltaTest, DeltasAreMergedIntoVariableLengthPayloads)
{
  VarDeltaIndex index{};
  constexpr uint64_t kKey = 1;
  constexpr uint32_t kDelta = 0x03040506;
  auto base = MakeVarPayload(kVarPayLen, 0);
  EXPECT_TRUE(index.Insert(kKey, kLen, base.data(), base.size()));
  EXPECT_TRUE(index.template Update<uint32_t>(kKey, kLen, kDelta, sizeof(uint32_t), nullptr,
                                              &AppendMerger<uint32_t>));

  auto expected = base;
  expected.resize(base.size() + sizeof(uint32_t));
  std::memcpy(&expected[base.size()], &kDelta, sizeof(uint32_t));
  EXPECT_EQ(ReadVar(index, kKey), expected);
}

/*############################################################################*
 * Test definitions: fixed-length wrappers
 *############################################################################*/

TEST(BTreeFixLenTest, WriteAPIsReturnPreviousPayloads)
{
  FixLenIndex index{};
  constexpr uint64_t kKey = 1;
  EXPECT_FALSE(index.Update(kKey, 10UL));
  EXPECT_FALSE(index.Delete(kKey));
  EXPECT_FALSE(index.Insert(kKey, 10UL));
  EXPECT_EQ(index.Insert(kKey, 20UL), 10UL);  // the existing payload is returned
  EXPECT_EQ(index.Read(kKey), 10UL);
  EXPECT_EQ(index.Upsert(kKey, 20UL), 10UL);
  EXPECT_EQ(index.Update(kKey, 30UL), 20UL);
  EXPECT_EQ(index.Delete(kKey), 30UL);
  EXPECT_FALSE(index.Read(kKey));
  EXPECT_FALSE(index.Upsert(kKey, 40UL));
  index.Write(kKey, 50UL);
  EXPECT_EQ(index.Read(kKey), 50UL);
}

TEST(BTreeFixLenTest, MergersAndDeltasAreAccepted)
{
  FixLenDeltaIndex index{};
  constexpr uint64_t kKey = 1;
  constexpr uint64_t kInitVal = 10;
  constexpr uint64_t kAddVal = 5;
  constexpr uint32_t kDelta = 3;
  index.Write(kKey, kInitVal, kLen, &AddMerger);
  EXPECT_EQ(index.Upsert(kKey, kAddVal, kLen, &AddMerger), kInitVal);
  EXPECT_EQ(index.Update(kKey, kAddVal, kLen, &AddMerger), kInitVal + kAddVal);
  EXPECT_EQ(index.template Update<uint32_t>(kKey, kDelta, kLen, &AddDeltaMerger),
            kInitVal + 2 * kAddVal);
  EXPECT_EQ(index.Read(kKey), kInitVal + 2 * kAddVal + kDelta);
}

TEST(BTreeFixLenTest, ScansAndBulkloadAreForwarded)
{
  FixLenIndex index{};
  index.Bulkload(MakeEntries(kRecNum), kBulkThreadNum);

  constexpr uint64_t kBegin = kRecNum / 4;
  constexpr uint64_t kEnd = kRecNum / 2;
  uint64_t expected = kBegin;
  for (auto iter = index.Scan(std::make_tuple(kBegin, kLen, true),  //
                              std::make_tuple(kEnd, kLen, false));
       iter; ++iter, ++expected) {
    ASSERT_EQ(iter.GetKey(), expected);
  }
  EXPECT_EQ(expected, kEnd);

  expected = kEnd;
  for (auto iter = index.ScanBackward(std::make_tuple(kBegin, kLen, false),  //
                                      std::make_tuple(kEnd, kLen, true));
       iter; ++iter, --expected) {
    ASSERT_EQ(iter.GetKey(), expected);
  }
  EXPECT_EQ(expected, kBegin);
  EXPECT_EQ(index.MemoryUsage(), index.GetIndex().MemoryUsage());
}

/*############################################################################*
 * Test definitions: bulkload
 *############################################################################*/

TEST(BTreeBulkloadTest, EntriesCanBeBulkloadedWithMultipleThreads)
{
  for (const size_t thread_num : {1UL, 2UL, kBulkThreadNum}) {
    Index index{};
    BulkloadWithThreads(index, MakeEntries(kRecNum), thread_num);
    VerifyRecords(index, kRecNum);
  }
}

TEST(BTreeBulkloadTest, ThreadsAreLimitedByEntriesPerThread)
{
  // the default number of entries for each thread limits the threads to one
  static_assert(kRecNum < bulkload::kDefaultEntriesPerThread);
  Index index{};
  index.Bulkload(MakeEntries(kRecNum), kBulkThreadNum);
  VerifyRecords(index, kRecNum);

  // two threads are used for the entries more than the limit
  constexpr size_t kEntriesPerThread = kRecNum / 2 + 1;
  Index limited{};
  limited.Bulkload(MakeEntries(kRecNum), kBulkThreadNum, kDefaultLeafFillFactor,
                   kDefaultInnerFillFactor, kEntriesPerThread);
  VerifyRecords(limited, kRecNum);
}

TEST(BTreeBulkloadTest, ZeroEntriesPerThreadThrowsException)
{
  Index index{};
  EXPECT_THROW(index.Bulkload(MakeEntries(kRecNum), kBulkThreadNum, kDefaultLeafFillFactor,
                              kDefaultInnerFillFactor, 0),
               std::invalid_argument);
  EXPECT_EQ(index.MemoryUsageDetailed().size(), 1UL);
}

TEST(BTreeBulkloadTest, PartialTreesWithDifferentHeightsAreMerged)
{
  // compute the number of entries for a partial tree with only leaf nodes,
  // which stops before its next level has more than two inner nodes
  constexpr auto kRecPerLeaf =  // NOLINTNEXTLINE(bugprone-narrowing-conversions)
      static_cast<uint32_t>(component::GetBulkCapacity<uint64_t>(kSmallPageSize)
                            * kDefaultLeafFillFactor)
      / kFixRecUsage;
  constexpr auto kRecPerInner =  // NOLINTNEXTLINE(bugprone-narrowing-conversions)
      static_cast<uint32_t>(component::GetBulkCapacity<uint64_t>(kSmallPageSize)
                            * kDefaultInnerFillFactor)
      / kFixRecUsage;  // an inner record also has a key, a pointer, and metadata
  constexpr size_t kMaxLeafNum = 2 * kRecPerInner;
  constexpr size_t kLowRecNum = kMaxLeafNum * kRecPerLeaf;

  // the second partition has one more leaf, which requires an inner level
  constexpr size_t kThreadNum = 2;
  constexpr size_t kTotalNum = kThreadNum * kLowRecNum + 1;
  Index index{kSmallPageSize};
  BulkloadWithThreads(index, MakeEntries(kTotalNum), kThreadNum);
  VerifyRecords(index, kTotalNum);

  // the lower partial tree has been raised to the height of the other one
  const auto& detailed = index.MemoryUsageDetailed();
  ASSERT_EQ(detailed.size(), 3UL);
  EXPECT_EQ(detailed.back().second, kSmallPageSize);  // only a root node

  // the bulkloaded tree can be modified
  for (uint64_t key = 0; key < kTotalNum; key += 2) {
    EXPECT_TRUE(index.Delete(key, kLen));
  }
  for (uint64_t key = kTotalNum; key < 2 * kTotalNum; ++key) {
    EXPECT_TRUE(index.Insert(key, kLen, key, kLen));
  }
  for (uint64_t key = 0; key < 2 * kTotalNum; ++key) {
    EXPECT_EQ(ReadFix(index, key).has_value(), key >= kTotalNum || key % 2 == 1);
  }
}

TEST(BTreeBulkloadTest, FillFactorsChangeNodeNum)
{
  constexpr double kLowFill = 0.5;
  Index dense{};
  dense.Bulkload(MakeEntries(kRecNum));
  Index sparse{};
  sparse.Bulkload(MakeEntries(kRecNum), 1, kLowFill, kLowFill);
  VerifyRecords(sparse, kRecNum);
  EXPECT_GT(sparse.MemoryUsage().second, dense.MemoryUsage().second);
}

TEST(BTreeBulkloadTest, InvalidFillFactorsThrowExceptions)
{
  const auto& entries = MakeEntries(kRecNum);
  constexpr double kTooSmall = 0.05;  // nodes would be merged immediately
  for (const double fill : {0.0, -0.5, 1.5, kTooSmall, std::numeric_limits<double>::quiet_NaN()}) {
    Index index{};
    EXPECT_THROW(index.Bulkload(entries, 1, fill), std::invalid_argument) << "fill: " << fill;
    EXPECT_THROW(index.Bulkload(entries, 1, kDefaultLeafFillFactor, fill), std::invalid_argument)
        << "fill: " << fill;
  }
}

TEST(BTreeBulkloadTest, BulkloadingIntoNonEmptyIndexThrowsException)
{
  const auto& entries = MakeEntries(kRecNum);
  Index index{};
  constexpr uint64_t kKey = kRecNum;
  EXPECT_TRUE(index.Insert(kKey, kLen, kKey, kLen));
  EXPECT_THROW(index.Bulkload(entries), std::logic_error);
  EXPECT_EQ(ReadFix(index, kKey), kKey);

  // a root leaf with only deleted records is regarded as non-empty
  EXPECT_TRUE(index.Delete(kKey, kLen));
  EXPECT_THROW(index.Bulkload(entries), std::logic_error);

  // empty entries are ignored without verification
  EXPECT_NO_THROW(index.Bulkload(std::vector<Entry>{}));
}

TEST(BTreeBulkloadTest, UnsortedEntriesThrowExceptionAndKeepIndexEmpty)
{
  auto entries = MakeEntries(kRecNum);
  std::swap(entries[kRecNum - 2], entries[kRecNum - 1]);  // after constructing many nodes
  for (const size_t thread_num : {1UL, kBulkThreadNum}) {
    Index index{};
    EXPECT_THROW(BulkloadWithThreads(index, entries, thread_num), std::invalid_argument);
    EXPECT_EQ(index.MemoryUsageDetailed().size(), 1UL);
    EXPECT_FALSE(ReadFix(index, 0));

    // the index remains available for bulkloading
    BulkloadWithThreads(index, MakeEntries(kRecNum), thread_num);
    VerifyRecords(index, kRecNum);
  }
}

TEST(BTreeBulkloadTest, DuplicateKeysAtPartitionBoundaryThrowException)
{
  constexpr size_t kPartSize = kRecNum / kBulkThreadNum;
  auto entries = MakeEntries(kRecNum);
  std::get<0>(entries[kPartSize]) = std::get<0>(entries[kPartSize - 1]);
  Index index{};
  EXPECT_THROW(BulkloadWithThreads(index, entries, kBulkThreadNum), std::invalid_argument);
  EXPECT_EQ(index.MemoryUsageDetailed().size(), 1UL);

  BulkloadWithThreads(index, MakeEntries(kRecNum), kBulkThreadNum);
  VerifyRecords(index, kRecNum);
}

}  // namespace b_tree::test
}  // namespace dbgroup::index
