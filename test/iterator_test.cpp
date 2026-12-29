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
#include "dbgroup/index/b_tree/iterator.hpp"

// C++ standard libraries
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// external libraries
#include <gtest/gtest.h>

// our libraries
#include <dbgroup/index/utility.hpp>  // IWYU pragma: keep (specializes IsVarLenData)

// local sources
#include "dbgroup/index/b_tree/b_tree.hpp"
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

/*############################################################################*
 * Global constants
 *############################################################################*/

/// @brief The number of records over multiple leaf nodes.
constexpr size_t kRecNum = 10000;

/// @brief The page size for variable-length keys and payloads.
constexpr size_t kLargePageSize = 2048;

/// @brief The number of records read before moving or destructing iterators.
constexpr size_t kHalfNum = kRecNum / 2;

/// @brief The length of fixed-length keys and payloads.
constexpr size_t kLen = sizeof(uint64_t);

/// @brief The flag for forward scans.
constexpr bool kForward = true;

/// @brief The flag for backward scans.
constexpr bool kBackward = false;

/*############################################################################*
 * Global type aliases
 *############################################################################*/

/// @brief A B+tree with fixed-length keys and payloads.
using Index = BTree<uint64_t, uint64_t>;

/// @brief A B+tree with variable-length keys and payloads.
using VarIndex = BTree<char*, std::byte*, VarComp>;

/*############################################################################*
 * Global utilities
 *############################################################################*/

/**
 * @param offset An offset added to keys and payloads.
 * @return An index with `kRecNum` records whose keys are `[offset, offset +
 * kRecNum)` and payloads are equal to their keys.
 */
auto
MakeIndex(                      //
    const uint64_t offset = 0)  //
    -> std::unique_ptr<Index>
{
  auto index = std::make_unique<Index>();
  for (uint64_t key = offset; key < offset + kRecNum; ++key) {
    index->Write(key, kLen, key, kLen);
  }
  return index;
}

/**
 * @param id The identifier of a key.
 * @return A variable-length key with a terminator.
 */
auto
MakeVarKey(           //
    const size_t id)  //
    -> std::string
{
  constexpr size_t kDigitNum = 8;
  const auto& num = std::to_string(id);
  return "key-" + std::string(kDigitNum - num.size(), '0') + num;
}

/**
 * @brief Read records with an iterator and check their keys and payloads.
 *
 * @tparam kIsForward A flag for indicating forward or backward order.
 * @param iter A target iterator.
 * @param begin The expected key of the first record.
 * @param num The number of records to be read (zero for reading all records).
 * @return The expected key of the next record.
 */
template <bool kIsForward>
auto
ReadRecords(  //
    Index::Iterator<kIsForward>& iter,
    uint64_t begin,
    const size_t num = 0)  //
    -> uint64_t
{
  for (size_t i = 0; iter && (num == 0 || i < num); ++i, ++iter) {
    const auto [key, payload] = *iter;
    EXPECT_EQ(key, begin);
    EXPECT_EQ(payload, begin);
    if constexpr (kIsForward) {
      ++begin;
    } else {
      --begin;
    }
  }
  return begin;
}

/*############################################################################*
 * Test definitions: destruction
 *############################################################################*/

TEST(BTreeIteratorTest, IteratorsCanBeDestructedBeforeEnd)
{
  auto index = MakeIndex();
  for (const size_t num : {0UL, 1UL, kHalfNum}) {
    {
      auto iter = index->Scan();
      if (num > 0) {
        EXPECT_EQ(ReadRecords(iter, 0, num), num);
      }
      EXPECT_TRUE(iter);
    }
    {
      auto iter = index->ScanBackward();
      if (num > 0) {
        EXPECT_EQ(ReadRecords(iter, kRecNum - 1, num), kRecNum - 1 - num);
      }
      EXPECT_TRUE(iter);
    }
  }

  // the released guards do not prevent the following scans
  auto iter = index->Scan();
  EXPECT_EQ(ReadRecords(iter, 0), kRecNum);
  EXPECT_FALSE(iter);
}

TEST(BTreeIteratorTest, ScansWithoutRecordsReturnEmptyIterators)
{
  Index index{};
  EXPECT_FALSE(index.Scan());
  EXPECT_FALSE(index.ScanBackward());

  index.Write(0UL, kLen, 0UL, kLen);
  constexpr uint64_t kKey = 1;
  EXPECT_FALSE(index.Scan(std::make_tuple(kKey, kLen, true)));
  EXPECT_FALSE(index.ScanBackward(std::nullopt, std::make_tuple(0UL, kLen, false)));
}

/*############################################################################*
 * Test definitions: move semantics
 *############################################################################*/

TEST(BTreeIteratorTest, MoveConstructedIteratorsContinueScans)
{
  auto index = MakeIndex();
  {
    auto iter = index->Scan();
    const auto next = ReadRecords(iter, 0, kHalfNum);
    auto moved = std::move(iter);
    EXPECT_FALSE(iter);  // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(ReadRecords(moved, next), kRecNum);
  }
  {
    auto iter = index->ScanBackward();
    const auto next = ReadRecords(iter, kRecNum - 1, kHalfNum);
    auto moved = std::move(iter);
    EXPECT_FALSE(iter);  // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(ReadRecords(moved, next), ~0UL);
  }
}

TEST(BTreeIteratorTest, MoveAssignedIteratorsReleaseTheirNodes)
{
  // use another index because a thread cannot hold the guards of the same GC
  auto index_a = MakeIndex();
  auto index_b = MakeIndex(kRecNum);
  {
    auto iter_a = index_a->Scan();
    ReadRecords(iter_a, 0, kHalfNum);
    auto iter_b = index_b->Scan();
    const auto next = ReadRecords(iter_b, kRecNum, kHalfNum);
    iter_a = std::move(iter_b);
    EXPECT_FALSE(iter_b);  // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(ReadRecords(iter_a, next), 2 * kRecNum);
  }
  {
    auto iter_a = index_a->ScanBackward();
    ReadRecords(iter_a, kRecNum - 1, kHalfNum);
    auto iter_b = index_b->ScanBackward();
    const auto next = ReadRecords(iter_b, 2 * kRecNum - 1, kHalfNum);
    iter_a = std::move(iter_b);
    EXPECT_FALSE(iter_b);  // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(ReadRecords(iter_a, next), kRecNum - 1);
  }

  // the guards of the moved iterators have been released
  auto iter_a = index_a->Scan();
  EXPECT_EQ(ReadRecords(iter_a, 0), kRecNum);
  auto iter_b = index_b->Scan();
  EXPECT_EQ(ReadRecords(iter_b, kRecNum), 2 * kRecNum);
}

TEST(BTreeIteratorTest, IteratorsCanBeMoveAssignedToEmptyOnes)
{
  auto index = MakeIndex();
  {
    Index::Iterator<kForward> iter{};
    EXPECT_FALSE(iter);
    iter = index->Scan();
    EXPECT_EQ(ReadRecords(iter, 0), kRecNum);
  }
  {
    Index::Iterator<kBackward> iter{};
    EXPECT_FALSE(iter);
    iter = index->ScanBackward();
    EXPECT_EQ(ReadRecords(iter, kRecNum - 1), ~0UL);
  }
}

TEST(BTreeIteratorTest, SelfMoveAssignmentKeepsPositions)
{
  auto index = MakeIndex();
  auto iter = index->Scan();
  const auto next = ReadRecords(iter, 0, kHalfNum);
  auto& alias = iter;  // avoid warnings for self-moving
  iter = std::move(alias);
  EXPECT_EQ(ReadRecords(iter, next), kRecNum);
}

/*############################################################################*
 * Test definitions: record lengths
 *############################################################################*/

TEST(BTreeIteratorTest, IteratorsReturnLengthsOfFixedLengthData)
{
  auto index = MakeIndex();
  auto iter = index->Scan();
  ASSERT_TRUE(iter);
  EXPECT_EQ(iter.GetKeyLength(), kLen);
  EXPECT_EQ(iter.GetPayloadLength(), kLen);
}

TEST(BTreeIteratorTest, IteratorsReturnVariableLengthData)
{
  constexpr size_t kNum = 1000;
  constexpr size_t kMaxLen = kMaxVarPaySize < 64 ? kMaxVarPaySize : 64;

  VarIndex index{kLargePageSize};
  std::vector<std::byte> payload(kMaxLen);
  for (size_t id = 0; id < kNum; ++id) {
    auto key = MakeVarKey(id);
    const auto pay_len = id % (kMaxLen + 1);
    std::memset(payload.data(), static_cast<int>(id), pay_len);
    ASSERT_TRUE(index.Insert(key.data(), key.size() + 1, payload.data(), pay_len));
  }

  size_t id = 0;
  for (auto iter = index.Scan(); iter; ++iter, ++id) {
    const auto& key = MakeVarKey(id);
    const auto pay_len = id % (kMaxLen + 1);
    ASSERT_EQ(iter.GetKeyLength(), key.size() + 1);
    ASSERT_STREQ(iter.GetKey(), key.c_str());
    ASSERT_EQ(iter.GetPayloadLength(), pay_len);
    const auto* pay = iter.GetPayload();
    const std::vector<std::byte> expected(pay_len, static_cast<std::byte>(id));
    ASSERT_TRUE(std::ranges::equal(std::span{pay, pay_len}, expected));
    const auto [key_ptr, pay_ptr] = *iter;
    EXPECT_EQ(key_ptr, iter.GetKey());
    EXPECT_EQ(pay_ptr, pay);
  }
  EXPECT_EQ(id, kNum);
}

TEST(BTreeIteratorTest, IteratorsRetainCopiedEndKeys)
{
  constexpr size_t kBegin = 10;
  constexpr size_t kMiddle = kRecNum / 2;
  constexpr size_t kEnd = kRecNum - 10;

  VarIndex index{kLargePageSize};
  std::vector<std::byte> payload(kLen);
  for (size_t id = 0; id < kRecNum; ++id) {
    auto key = MakeVarKey(id);
    ASSERT_TRUE(index.Insert(key.data(), key.size() + 1, payload.data(), kLen));
  }

  // iterators must not refer to the given keys after their construction
  const auto release_key = [](std::unique_ptr<std::string>& key) {
    std::ranges::fill(*key, '\0');
    key.reset();
  };

  {
    auto begin_key = std::make_unique<std::string>(MakeVarKey(kBegin));
    auto end_key = std::make_unique<std::string>(MakeVarKey(kEnd));
    auto iter = index.Scan(std::make_tuple(begin_key->data(), begin_key->size() + 1, true),
                           std::make_tuple(end_key->data(), end_key->size() + 1, true));
    release_key(begin_key);
    release_key(end_key);

    size_t id = kBegin;
    for (; iter && id != kMiddle; ++iter, ++id) {
      ASSERT_STREQ(iter.GetKey(), MakeVarKey(id).c_str());
    }
    auto constructed = std::move(iter);
    decltype(constructed) assigned{};
    assigned = std::move(constructed);
    for (; assigned; ++assigned, ++id) {
      ASSERT_STREQ(assigned.GetKey(), MakeVarKey(id).c_str());
    }
    EXPECT_EQ(id, kEnd + 1);
  }
  {
    auto begin_key = std::make_unique<std::string>(MakeVarKey(kBegin));
    auto end_key = std::make_unique<std::string>(MakeVarKey(kEnd));
    auto iter = index.ScanBackward(std::make_tuple(begin_key->data(), begin_key->size() + 1, true),
                                   std::make_tuple(end_key->data(), end_key->size() + 1, true));
    release_key(begin_key);
    release_key(end_key);

    size_t id = kEnd;
    for (; iter && id != kMiddle; ++iter, --id) {
      ASSERT_STREQ(iter.GetKey(), MakeVarKey(id).c_str());
    }
    auto constructed = std::move(iter);
    decltype(constructed) assigned{};
    assigned = std::move(constructed);
    for (; assigned; ++assigned, --id) {
      ASSERT_STREQ(assigned.GetKey(), MakeVarKey(id).c_str());
    }
    EXPECT_EQ(id, kBegin - 1);
  }
}

}  // namespace b_tree::test
}  // namespace dbgroup::index
