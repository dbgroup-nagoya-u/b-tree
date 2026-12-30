# B<sup>+</sup>-Trees

[![Ubuntu 26.04](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/ubuntu_26.yaml/badge.svg?branch=main)](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/ubuntu_26.yaml) [![Ubuntu 24.04](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/ubuntu_24.yaml/badge.svg?branch=main)](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/ubuntu_24.yaml) [![Ubuntu 22.04](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/ubuntu_22.yaml/badge.svg?branch=main)](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/ubuntu_22.yaml) [![macOS](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/mac.yaml/badge.svg?branch=main)](https://github.com/dbgroup-nagoya-u/b-tree/actions/workflows/mac.yaml)

This repository contains open source implementations of a B<sup>+</sup>-tree [^1] [^2] for research use. The purpose of this implementation is to reproduce a B<sup>+</sup>-tree and measure its performance.

- [Build](#build)
    - [Prerequisites](#prerequisites)
    - [Build Options](#build-options)
    - [Build and Run Unit Tests](#build-and-run-unit-tests)
- [Usage](#usage)
    - [Linking by CMake](#linking-by-cmake)
    - [Construction](#construction)
    - [Read/Write APIs](#readwrite-apis)
- [Acknowledgments](#acknowledgments)

## Build

### Prerequisites

```bash
sudo apt update && sudo apt install -y \
  build-essential \
  cmake
```

### Build Options

#### Tuning Parameters

- `B_TREE_MAX_VARLEN_KEY_SIZE`: The expected maximum size of a variable-length key (default `256`).
- `B_TREE_MAX_VARLEN_PAYLOAD_SIZE`: The expected maximum size of a variable-length payload (default `256`).
- `B_TREE_MAX_PREFETCH_SIZE`: The maximum size of a region to be prefetched from the head of each node (default `1024`).
- `B_TREE_MAX_PREFETCH_PAGE_SIZE`: The maximum page size of nodes to be prefetched (default `4096`). Nodes are not prefetched if their page size exceeds this value.

#### Build Options for Unit Testing

Please refer to [index-fixtures](https://github.com/dbgroup-nagoya-u/index-fixtures?tab=readme-ov-file#build-options) for more build options.

- `B_TREE_BUILD_TESTS`: Build unit tests for this library if `ON` (default `OFF`).

ThreadSanitizer (`DBGROUP_TEST_SANITIZER=thread`) loads `test/tsan.supp` automatically to suppress races caused by optimistic reads of node fields.

### Build and Run Unit Tests

```bash
cmake -S . -B build/release \
  -DCMAKE_BUILD_TYPE=Release \
  -DB_TREE_BUILD_TESTS=ON
cmake --build build/release --parallel
ctest --test-dir build/release
```

## Usage

### Linking by CMake

Add this library to your build in `CMakeLists.txt`.

```cmake
FetchContent_Declare(
    b-tree
    GIT_REPOSITORY "https://github.com/dbgroup-nagoya-u/b-tree.git"
    GIT_TAG "<commit_tag_you_want_to_use>"
)
FetchContent_MakeAvailable(b-tree)

add_executable(
    <target_bin_name>
    [<source> ...]
)
target_link_libraries(
    <target_bin_name> PRIVATE
    dbgroup::b_tree
)
```

### Construction

Use `BTree::Builder` to construct a B<sup>+</sup>-tree with non-default parameters. Parameters that are not set use their default values.

```cpp
using BTree_t = ::dbgroup::index::b_tree::BTree<uint64_t, uint64_t>;

auto tree = BTree_t::Builder{}
                .SetPageSize(8192)
                .SetGCInterval(10)
                .SetGCThreadNum(1)
                .SetMinNodeSize(1024)
                .SetMaxMergedSize(4096)
                .SetScanFallback(2)
                .Build();  // std::unique_ptr<BTree_t>
```

`BTreeFixLen::Builder` provides the same setters, and its `Build` returns `std::unique_ptr<BTreeFixLen>`.

- `SetPageSize`: The page size for each node (default: `1024`). This must be a power of two in [512, 65536] and large enough to store three records of the maximum size (e.g., 1024-byte pages can store keys of up to 256 bytes with 8-byte payloads). With the default maximum sizes of variable-length data, indexes with both variable-length keys and payloads require 2048-byte or larger pages.
- `SetGCInterval`: The interval of garbage collection in milliseconds (default: `100`).
- `SetGCThreadNum`: The number of worker threads for garbage collection (default: `1`).
- `SetMinNodeSize`: Invoking a merge-operation if the size of a node becomes lower than this threshold (default: `page_size / 8` or the maximum size of merged nodes if smaller). This threshold must not exceed the maximum size of merged nodes.
- `SetMaxMergedSize`: Merging a node with its right sibling only if their total size does not exceed this threshold (default: `page_size / 2`). This threshold must not exceed the page size.
- `SetScanFallback`: The number of retries for copying each leaf node before scans fall back to shared locks (default: `64Ki / page_size`, e.g., `64` for 1 KiB pages and `1` for 64 KiB pages). This prevents scans of large leaf nodes from starving under frequent writes, while small ones rarely reach the limit. For example, `0` acquires a shared lock after the first failure, and `kNoFallback` disables fallback. The other procedures (i.e., traversal in inner nodes, point reads, and write operations) do not fall back.
- `SetGC`: A garbage collector shared with other indexes. If it is set, the B<sup>+</sup>-tree shares it, and so the parameters of garbage collection are ignored.

If any parameter is invalid, `Build` throws `std::invalid_argument`.

### Read/Write APIs

We provide the same read/write APIs for the implemented indexes. See [here](https://github.com/dbgroup-nagoya-u/index-benchmark/wiki/Common-APIs-for-Index-Implementations) for common APIs and usage examples.

### Comparators for In-Place Comparison

This library copies stored keys into an aligned buffer and passes them to `operator()` of a comparator by default. If a comparator also has `CompareInPlace` (i.e., it satisfies the `::dbgroup::index::InPlaceComparable` concept in [cpp-utility](https://github.com/dbgroup-nagoya-u/cpp-utility)), searches in each node use this function to compare keys without copying them. This is effective for variable-length keys, which are used by specializing `::dbgroup::index::IsVarLenData`, and large fixed-length keys. Note that nodes with a few fixed-length keys (at most 512 bytes in total) of up to 64 bytes are searched linearly instead of using binary search.

```cpp
struct Comp {
  auto operator()(const Key& lhs, const Key& rhs) const noexcept -> bool;  // lhs < rhs

  // return a negative value, zero, or a positive value if key is less than, equal to, or greater than index_key
  auto CompareInPlace(const Key& key, size_t key_len, const void* index_key, size_t index_key_len) const noexcept -> int;
};
```

`CompareInPlace` must have the same order as `operator()`. Since `index_key` may be corrupted by concurrent writes, this function must read only `[index_key, index_key + index_key_len)` regardless of its contents. Since `index_key` may also be unaligned, the alignment of keys must be one (e.g., strings and packed structures); otherwise, providing `CompareInPlace` causes a compile error. `::dbgroup::index::CompareAsCString` provides this function for null-terminated strings.

## Acknowledgments

This work is based on results from project JPNP16007 commissioned by the New Energy and Industrial Technology Development Organization (NEDO), and it was supported partially by KAKENHI (JP20K19804, JP21H03555, JP22H03594, and JP25K21206).

We used Claude, a generative AI model developed by Anthropic, to assist with development tasks such as debugging.

<!-- cSpell:disable -->
[^1]: [P. L. Lehman and S. B. Yao, "Efficient locking for concurrent operations on B-trees," ACM TODS, vol. 6, no. 4, pp. 650–670, 1981.](https://doi.org/10.1145/319628.319663)
[^2]: [I. Jaluta, S. Sippu, and E. Soisalon-Soininen, "Concurrency control and recovery for balanced B-link trees," VLDB J., vol. 14, no. 2, pp. 257–277, 2005.](https://doi.org/10.1007/s00778-004-0140-6)
