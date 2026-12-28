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

// C++ standard libraries
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <future>
#include <memory>
#include <optional>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

// external libraries
#include <gtest/gtest.h>

// our libraries
#include <dbgroup/lock/omcs_lock.hpp>
#include <dbgroup/lock/optimistic_lock.hpp>
#include <dbgroup/memory/epoch_based_gc.hpp>

// local sources
#include "dbgroup/index/b_tree/b_tree.hpp"
#include "dbgroup/index/b_tree/utility.hpp"

namespace dbgroup::index::b_tree::test
{
/*############################################################################*
 * Global constants
 *############################################################################*/

/// @brief The number of records in the key space, half of which always exist.
constexpr uint64_t kKeyNum = 256;

/// @brief The number of operations of each writer.
constexpr size_t kWriteNum = 5000;

/// @brief The number of threads for each type of operations.
constexpr size_t kThreadNum = 2;

/// @brief The page size for frequent SMOs.
constexpr size_t kPageSize = 512;

/// @brief The length of keys.
constexpr size_t kLen = sizeof(uint64_t);

/// @brief The numbers of retries to be tested.
constexpr std::array<size_t, 4> kScanFallbacks{0, 1, 4, kNoFallback};

/// @brief The number of verification failures injected into optimistic reads.
constexpr size_t kFailNum = 1000;

/// @brief A time interval for checking that a thread is blocked.
constexpr std::chrono::milliseconds kBlockedTime{50};

/*############################################################################*
 * Global classes
 *############################################################################*/

/**
 * @brief A payload for detecting inconsistent reads.
 *
 */
struct WidePayload {
  /// @brief The same values in consistent payloads.
  std::array<uint64_t, 2> values{};
};

/**
 * @brief A lock for injecting verification failures into optimistic reads.
 *
 * @tparam Base A base lock class.
 * @note Static members are not thread-safe, so use this only in a single thread.
 */
template <class Base>
class UnstableLock : public Base
{
 public:
  /*##########################################################################*
   * Public classes
   *##########################################################################*/

  /**
   * @brief A guard that fails in verification until falling back to locks.
   *
   */
  class OptGuard : public Base::OptGuard
  {
   public:
    /*########################################################################*
     * Public constructors and assignment operators
     *########################################################################*/

    OptGuard() = default;

    /**
     * @param lock The address of a target lock.
     */
    explicit OptGuard(  //
        Base* const lock) noexcept
        : Base::OptGuard{lock->GetVersion()}
        , lock_{lock}
    {
    }

    /*########################################################################*
     * Public APIs
     *########################################################################*/

    /**
     * @param mask A bitmask for representing bits to be verified.
     * @param max_retry The maximum number of retries before fallback.
     * @retval true if a target version does not change from an expected one.
     * @retval false otherwise.
     */
    [[nodiscard]]
    auto
    VerifyVersion(  //
        const uint32_t mask = kNoMask,
        const size_t max_retry = kNoFallback) noexcept  //
        -> bool
    {
      if (mask != kNoMask) {
        search_can_fall_back_ |= max_retry != kNoFallback;
        return Base::OptGuard::VerifyVersion(mask, max_retry);
      }

      ++read_num_;
      if (fail_num_ > 0) {
        if (failed_num_ <= max_retry) {
          --fail_num_;
          ++failed_num_;
          std::ignore = lock_->LockX();  // make the current read fail
        } else if (!writer_.valid()) {
          // the shared lock must block writers until this verification
          writer_ = std::async(std::launch::async, [lock = lock_] { std::ignore = lock->LockX(); });
          EXPECT_EQ(writer_.wait_for(kBlockedTime), std::future_status::timeout);
        }
      }
      return Base::OptGuard::VerifyVersion(mask, max_retry);
    }

   private:
    /*########################################################################*
     * Internal member variables
     *########################################################################*/

    /// @brief The address of a target lock.
    Base* lock_{};

    /// @brief The number of injected failures.
    size_t failed_num_{};
  };

  /*##########################################################################*
   * Public APIs
   *##########################################################################*/

  /**
   * @return A guard instance with the current version value.
   */
  [[nodiscard]]
  auto
  GetVersion() noexcept  //
      -> OptGuard
  {
    return OptGuard{this};
  }

  /**
   * @brief Run a procedure and count reads of leaf nodes in it.
   *
   * @tparam Proc A class of procedures.
   * @param failures The number of failures to be injected.
   * @param proc A target procedure.
   * @return The number of reads of leaf nodes.
   */
  template <class Proc>
  static auto
  CountReads(  //
      const size_t failures,
      const Proc& proc)  //
      -> size_t
  {
    fail_num_ = failures;
    read_num_ = 0;
    proc();
    fail_num_ = 0;
    fell_back_ = writer_.valid();
    if (fell_back_) {
      writer_.get();  // the shared lock has been released
    }
    return read_num_;
  }

  /*##########################################################################*
   * Public member variables
   *##########################################################################*/

  /// @brief The remaining number of failures to be injected.
  static inline size_t fail_num_{};

  /// @brief The number of verifications with all the bits.
  static inline size_t read_num_{};

  /// @brief A flag for indicating that the last procedure used a shared lock.
  static inline bool fell_back_{};

  /// @brief A flag for indicating that searching a node may use a shared lock.
  static inline bool search_can_fall_back_{};

  /// @brief A writer blocked by a shared lock.
  static inline std::future<void> writer_{};
};

/*############################################################################*
 * Fixture class definition
 *############################################################################*/

template <class Lock>
class FallbackFixture : public ::testing::Test
{
 protected:
  /*##########################################################################*
   * Internal type aliases
   *##########################################################################*/

  using GC = ::dbgroup::memory::EpochBasedGC<>;
  using Index = BTree<uint64_t, WidePayload, std::less<>, GC, Lock>;
  using Unstable = UnstableLock<Lock>;
  using UnstableIndex = BTree<uint64_t, WidePayload, std::less<>, GC, Unstable>;

  /*##########################################################################*
   * Internal utilities
   *##########################################################################*/

  /**
   * @brief Check a record read by an operation.
   *
   * @param key The key of the record.
   * @param payload The payload of the record.
   * @retval true if the payload has been read consistently.
   * @retval false otherwise.
   */
  static auto
  IsConsistent(  //
      const uint64_t key,
      const WidePayload& payload)  //
      -> bool
  {
    const auto& [values] = payload;
    for (const auto value : values) {
      if (value != values[0]) return false;
    }
    return values[0] % kKeyNum == key;
  }

  /**
   * @brief Scan all the records and check their order and payloads.
   *
   * @tparam kForward A flag for indicating forward or backward order.
   * @param index A target index.
   */
  template <bool kForward>
  static void
  VerifyScan(  //
      Index& index)
  {
    size_t even_num = 0;
    std::optional<uint64_t> prev{};
    const auto check = [&](auto iter) {
      for (; iter; ++iter) {
        const auto [key, payload] = *iter;
        ASSERT_TRUE(IsConsistent(key, payload));
        if (prev) {
          ASSERT_TRUE(kForward ? *prev < key : key < *prev);
        }
        prev = key;
        even_num += static_cast<size_t>(key % 2 == 0);
      }
    };
    if constexpr (kForward) {
      check(index.Scan());
    } else {
      check(index.ScanBackward());
    }
    ASSERT_EQ(even_num, kKeyNum / 2);
  }

  /**
   * @brief Check that each copy of leaf nodes falls back after given retries.
   *
   * @param index A target index.
   * @param scan_fallback The expected number of retries before fallback.
   */
  static void
  VerifyScanFallback(  //
      UnstableIndex& index,
      const size_t scan_fallback)
  {
    for (uint64_t key = 0; key < kKeyNum; ++key) {
      index.Write(key, kLen, WidePayload{{key, key}}, sizeof(WidePayload));
    }

    constexpr auto kMid = kKeyNum / 2;
    const auto verify = [&](const auto& scan, const size_t rec_num) {
      const auto proc = [&] {
        size_t cnt = 0;
        for (auto iter = scan(); iter; ++iter, ++cnt) {
          const auto [key, payload] = *iter;
          ASSERT_TRUE(IsConsistent(key, payload));
        }
        ASSERT_EQ(cnt, rec_num);
      };

      // every leaf node is read once without failures
      const auto leaf_num = Unstable::CountReads(0, proc);
      EXPECT_FALSE(Unstable::fell_back_);

      const auto read_num = Unstable::CountReads(leaf_num * kFailNum, proc);
      EXPECT_EQ(read_num, leaf_num * (scan_fallback + 2));
      EXPECT_TRUE(Unstable::fell_back_);
    };
    Unstable::search_can_fall_back_ = false;
    verify([&] { return index.Scan(); }, kKeyNum);
    verify([&] { return index.Scan(std::make_tuple(kMid, kLen, true)); }, kMid);
    verify([&] { return index.ScanBackward(); }, kKeyNum);
    verify([&] { return index.ScanBackward(std::nullopt, std::make_tuple(kMid, kLen, false)); },
           kMid);
    EXPECT_FALSE(Unstable::search_can_fall_back_);
  }

  /**
   * @brief Read and scan records while the other threads are modifying them.
   *
   * Even keys always exist and are updated, and odd keys are inserted/deleted
   * to invoke SMOs.
   *
   * @param index A target index.
   */
  static void
  VerifyConcurrentReads(  //
      Index& index)
  {
    for (uint64_t key = 0; key < kKeyNum; key += 2) {
      index.Write(key, kLen, WidePayload{{key, key}}, sizeof(WidePayload));
    }

    std::atomic_size_t running{kThreadNum};
    std::vector<std::thread> threads{};
    for (size_t id = 0; id < kThreadNum; ++id) {
      threads.emplace_back([&index, &running, id] {
        for (size_t i = id; i < kWriteNum; ++i) {
          const auto key = (i * 7) % kKeyNum;
          const auto val = key + (i * kKeyNum);
          if (key % 2 == 0 || (i / kKeyNum) % 2 == 0) {
            index.Write(key, kLen, WidePayload{{val, val}}, sizeof(WidePayload));
          } else {
            index.Delete(key, kLen);
          }
        }
        --running;
      });
      threads.emplace_back([&index, &running] {
        typename Index::PayloadBuf buf{};
        for (uint64_t key = 0; running > 0; key = (key + 1) % kKeyNum) {
          const auto exist = index.Read(key, kLen, &buf);
          ASSERT_TRUE(exist || key % 2 == 1);
          if (exist) {
            ASSERT_TRUE(IsConsistent(key, buf.Get()));
          }
        }
      });
      threads.emplace_back([&index, &running] {
        while (running > 0) {
          VerifyScan<true>(index);
          VerifyScan<false>(index);
        }
      });
    }
    for (auto& thread : threads) {
      thread.join();
    }
  }
};

/*############################################################################*
 * Preparation for typed testing
 *############################################################################*/

using TestTargets = ::testing::Types<  //
    ::dbgroup::lock::OMCSLock,
    ::dbgroup::lock::OptimisticLock>;
TYPED_TEST_SUITE(FallbackFixture, TestTargets);

/*############################################################################*
 * Unit test definitions
 *############################################################################*/

TYPED_TEST(FallbackFixture, ScansFallBackAfterGivenRetries)
{
  using Index = typename TestFixture::UnstableIndex;
  for (const size_t scan_fallback : {0UL, 1UL, 4UL}) {
    const auto index = typename Index::Builder{}  //
                           .SetPageSize(kPageSize)
                           .SetScanFallback(scan_fallback)
                           .Build();
    TestFixture::VerifyScanFallback(*index, scan_fallback);
  }
}

TYPED_TEST(FallbackFixture, DefaultScanFallbackDependsOnPageSize)
{
  using Index = typename TestFixture::UnstableIndex;
  for (const auto& [page_size, scan_fallback] : {
           std::pair{512UL, 128UL},
           std::pair{4096UL, 16UL},
           std::pair{65536UL, 1UL},
       }) {
    const auto index = typename Index::Builder{}.SetPageSize(page_size).Build();
    TestFixture::VerifyScanFallback(*index, scan_fallback);
  }
}

TYPED_TEST(FallbackFixture, ScansWithNoFallbackKeepOptimisticReads)
{
  using Index = typename TestFixture::UnstableIndex;
  using Unstable = typename TestFixture::Unstable;

  const auto index = typename Index::Builder{}.SetScanFallback(kNoFallback).Build();
  index->Write(0, kLen, WidePayload{}, sizeof(WidePayload));
  EXPECT_EQ(Unstable::CountReads(kFailNum, [&] { EXPECT_TRUE(index->Scan()); }), kFailNum + 1);
  EXPECT_FALSE(Unstable::fell_back_);
}

TYPED_TEST(FallbackFixture, PointReadsDoNotFallBack)
{
  using Index = typename TestFixture::UnstableIndex;
  using Unstable = typename TestFixture::Unstable;

  const auto index = typename Index::Builder{}.SetScanFallback(0).Build();
  index->Write(0, kLen, WidePayload{}, sizeof(WidePayload));
  typename Index::PayloadBuf buf{};
  Unstable::search_can_fall_back_ = false;
  EXPECT_EQ(Unstable::CountReads(kFailNum, [&] { EXPECT_TRUE(index->Read(0, kLen, &buf)); }),
            kFailNum + 1);
  EXPECT_FALSE(Unstable::fell_back_);
  EXPECT_FALSE(Unstable::search_can_fall_back_);
}

TYPED_TEST(FallbackFixture, ConcurrentReadsAreConsistent)
{
  using Index = typename TestFixture::Index;
  for (const auto scan_fallback : kScanFallbacks) {
    const auto index = typename Index::Builder{}  //
                           .SetPageSize(kPageSize)
                           .SetScanFallback(scan_fallback)
                           .Build();
    TestFixture::VerifyConcurrentReads(*index);
  }
}

TYPED_TEST(FallbackFixture, ConstructorsAcceptScanFallback)
{
  using GC = typename TestFixture::GC;
  using Index = typename TestFixture::Index;

  Index index{kPageSize, 1, 1, std::nullopt, std::nullopt, 0};
  TestFixture::VerifyConcurrentReads(index);

  Index shared_gc_index{std::make_shared<GC>(1), kPageSize, std::nullopt, std::nullopt, 0};
  TestFixture::VerifyConcurrentReads(shared_gc_index);
}

}  // namespace dbgroup::index::b_tree::test
