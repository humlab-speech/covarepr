#include "prim.h"

namespace cvp {

// MATLAB's linspace, in its order of operations
arma::vec linspace(double d1, double d2, int n) {
  if (n <= 0) return arma::vec();
  if (n == 1) return arma::vec{d2};
  const double n1 = n - 1;
  arma::vec y(n);
  if (d1 == -d2 && n > 2) {
    for (int i = 0; i < n; ++i) y(i) = (2 * i - n1) * (d2 / n1);
    if ((n - 1) % 2 == 0) y((n - 1) / 2) = 0;
  } else if (d1 == d2) {
    y.fill(d1);
    return y;
  } else {
    for (int i = 0; i < n; ++i) y(i) = d1 + i * (d2 - d1) / n1;
  }
  y(0) = d1;
  y(n - 1) = d2;
  return y;
}

}
