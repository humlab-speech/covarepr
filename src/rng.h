// Random numbers for algorithms (plan F4). Core code takes a cvp::Rng; the R binding supplies R's generator
// (set.seed works), parity tests supply the draws recorded from MATLAB (SeqRng). No MATLAB generator is cloned.
#pragma once
#include <stdexcept>
#include <vector>

namespace cvp {

class Rng {
 public:
  virtual ~Rng() = default;
  virtual double uniform() = 0;  // (0, 1), as rand
  virtual double normal() = 0;   // N(0, 1), as randn
};

// Replays recorded draws in order; throws "rng: ..." when more are requested than were recorded.
class SeqRng : public Rng {
 public:
  SeqRng(std::vector<double> u, std::vector<double> n) : u_(std::move(u)), n_(std::move(n)) {}
  double uniform() override { return next(u_, iu_, "uniform"); }
  double normal() override { return next(n_, in_, "normal"); }
  std::size_t used_uniform() const { return iu_; }
  std::size_t used_normal() const { return in_; }

 private:
  static double next(const std::vector<double>& v, std::size_t& i, const char* kind) {
    if (i >= v.size()) throw std::runtime_error(std::string("rng: recorded ") + kind + " draws exhausted");
    return v[i++];
  }
  std::vector<double> u_, n_;
  std::size_t iu_ = 0, in_ = 0;
};

}
