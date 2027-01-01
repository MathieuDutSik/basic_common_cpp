// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "Valuation.h"
#include <algorithm>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>
// clang-format on

/*
  The valuations of Valuation.h, Z u {+infinity}: the order (+infinity
  above every integer, the minimum of a family), the sums (+infinity
  absorbs), the printing and the hash.
 */

int main() {
  int n_error = 0;
  auto check = [&](bool cond, std::string const &what) -> void {
    if (!cond) {
      std::cerr << "Test_Valuation: failed: " << what << "\n";
      n_error++;
    }
  };
  Valuation const inf = Valuation::infinite();
  Valuation const three = 3;
  Valuation const minus_two = -2;
  // the order
  check(inf == Valuation::infinite(), "inf == inf");
  check(!(inf < inf) && !(inf > inf), "inf is not above itself");
  check(three < inf && minus_two < inf, "an integer is below inf");
  check(inf > 1000000000, "inf is above a large integer");
  check(minus_two < three && three == 3 && 3 == three, "the integers");
  check(three != inf && inf != three, "an integer is not inf");
  // the minimum of a family, starting at the minimum of the empty family
  Valuation best = inf;
  for (int v : {5, 7, 4}) {
    best = std::min(best, Valuation(v));
  }
  check(best == 4, "the minimum of 5, 7, 4");
  check(std::min(inf, inf).is_infinite(), "the minimum of inf and inf");
  // the sums
  check((three + minus_two) == 1, "3 + (-2)");
  check((three + inf).is_infinite() && (inf + three).is_infinite(),
        "inf absorbs");
  check((inf - 5).is_infinite() && (three - 5) == -2, "the shifts");
  Valuation acc = three;
  acc += minus_two;
  check(acc == 1 && acc.is_finite() && acc.value() == 1, "+=");
  acc += inf;
  check(acc.is_infinite(), "+= inf");
  // the printing
  std::ostringstream os;
  os << three << " " << inf;
  check(os.str() == "3 inf", "the printing");
  // the hash: equal valuations, equal hashes; inf differs from 0
  check(seeded_hash(inf, 7) == seeded_hash(Valuation::infinite(), 7),
        "the hash of inf");
  check(seeded_hash(Valuation(0), 7) != seeded_hash(inf, 7),
        "the hashes of 0 and inf");
  std::unordered_set<Valuation> set{inf, three, Valuation(3), Valuation(0)};
  check(set.size() == 3, "an unordered set of valuations");
  if (n_error > 0) {
    std::cerr << "Test_Valuation: " << n_error << " errors\n";
    return 1;
  }
  std::cerr << "Test_Valuation: all checks passed\n";
  return 0;
}
