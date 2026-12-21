#ifndef BAG_H
#define BAG_H

// Frontier bag used by the PASGAL algorithms.  chunkbag is the default;
// build with -DUSE_HASHBAG (e.g. `make HASHBAG=1`) to get the original
// hashbag for comparison.

#include <cstddef>

#include "chunkbag.h"
#include "hashbag.h"
#include "parlay/parallel.h"

#ifdef USE_HASHBAG
template <class ET>
using Bag = hashbag<ET>;
#else
template <class ET>
using Bag = chunkbag<ET>;
#endif

// Builds a bag over a universe of n elements.  max_inserts bounds the
// number of insert() calls between two pack/clear calls, duplicates
// included.  hashbag ignores it and keeps its original sizing (2n-4n
// slots at load factor 0.5).  chunkbag needs an exact slot count and
// aborts on overflow, so it gets max_inserts plus one partially filled
// chunk per worker.
template <class ET>
Bag<ET> make_bag(size_t n, size_t max_inserts) {
#ifdef USE_HASHBAG
  (void)max_inserts;
  return Bag<ET>(n);
#else
  (void)n;
  return Bag<ET>(max_inserts +
                 parlay::num_workers() * chunkbag<ET>::CHUNK_SIZE);
#endif
}

// For algorithms that insert each element at most once between packs.
template <class ET>
Bag<ET> make_bag(size_t n) {
  return make_bag<ET>(n, n);
}

#endif  // BAG_H
