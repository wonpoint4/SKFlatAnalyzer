#ifndef S2COMB_MINNLO_REWEIGHTER_H
#define S2COMB_MINNLO_REWEIGHTER_H

#include "TLorentzVector.h"
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Standalone counterpart of Zew_recoil/minnlo_reweight.py.
// Return values multiply the original signed event weight; no generator weight
// normalization or rounding is performed by this class. Legacy Weight/Evaluate
// retain their existing clipping; the weak-only API below does not clip.
// Mass/pT coefficient lookups use the nearest normal bin outside the axes;
// event momenta and angular kernels retain their original values.
class MiNNLOReweighter {
public:
  enum class Frame { CS = 0, Recoil = 1, Natural = 2 };
  enum class Mode { Off = -1, Global = 0, Mass = 1, MassPt = 2,
                    MassChannel = 3, MassPtChannel = 4,
                    MassChannel10 = 3, MassPtChannel10 = 4,
                    MassChannel3 = 5, MassPtChannel3 = 6 };
  enum class EWOrder { WeakLO, WeakNLOHO };
  enum class InvalidPolicy { Throw, Unity };

  struct Options {
    Frame frame = Frame::Natural;
    Mode rate = Mode::MassChannel;
    Mode a0 = Mode::Off;
    Mode a4 = Mode::MassPtChannel;
    InvalidPolicy onInvalid = InvalidPolicy::Throw;
    bool allowDiagnostic = false;
  };

  struct Particle {
    int pid = 0, status = 0;
    TLorentzVector p4;
    Particle() = default;
    Particle(int id, int state, const TLorentzVector& momentum)
        : pid(id), status(state), p4(momentum) {}
  };

  struct Kernel {
    bool valid = false;
    double b = 0., b0 = 0., b4 = 0.;
    Kernel() = default;
    Kernel(double base, double even, double odd)
        : valid(true), b(base), b0(even), b4(odd) {}
  };

  struct Event {
    bool valid = false;
    std::string status = "unmapped_event";
    double mass = 0., pt = 0.; // ORIGINAL dilepton kinematics for bin lookup
    int channel = -1, jetPid = 0, emittedIndex = -1;
    std::array<int, 3> bornFlavors{{0, 0, 0}}; // +beam, -beam, mapped jet
    std::string merge;
    TLorentzVector plus, minus, jet; // mapped vectors
    std::array<Kernel, 3> kernels;
    std::array<double, 4> geometry{{0., 0., 0., 0.}}; // c1,c2,rho,axis-dot
  };

  struct Fallback {
    int role = -1, point = 0;
    Mode mode = Mode::Off;
    int mbin = -1, ptbin = -1, channel = -1;
    int kind = -1; // 0: flavor donor, 1: pT pooling; values already in ROOT
    Mode sourceMode = Mode::Off;
    int sourceChannel = -1;
  };

  struct Result {
    double factor = 1., rate = 1., angular = 1.;
    double A0 = 0., A4 = 0., deltaA0 = 0., deltaA4 = 0.;
    std::string status;
    int point = 0;
    std::vector<Fallback> fallbacks;
  };

  class CalibrationError : public std::runtime_error {
  public:
    explicit CalibrationError(const std::string& reason) : std::runtime_error(reason) {}
  };

  explicit MiNNLOReweighter(const std::string& calibration);
  MiNNLOReweighter(const std::string& calibration, const Options& options);
  ~MiNNLOReweighter();
  MiNNLOReweighter(MiNNLOReweighter&&) noexcept;
  MiNNLOReweighter& operator=(MiNNLOReweighter&&) noexcept;
  MiNNLOReweighter(const MiNNLOReweighter&) = delete;
  MiNNLOReweighter& operator=(const MiNNLOReweighter&) = delete;

  Event MapEvent(const std::vector<Particle>& lhe) const;
  Result Evaluate(const std::vector<Particle>& lhe, double s2eff,
                  EWOrder order = EWOrder::WeakNLOHO) const;
  Result Evaluate(const Event& event, double s2eff,
                  EWOrder order = EWOrder::WeakNLOHO) const;
  double Weight(const std::vector<Particle>& lhe, double s2eff,
                EWOrder order = EWOrder::WeakNLOHO) const;
  double Weight(const Event& event, double s2eff,
                EWOrder order = EWOrder::WeakNLOHO) const;
  // Empty points means all configured points, in Points() order. Mapping occurs
  // once, even when evaluating all 22 points.
  std::vector<double> Weights(const std::vector<Particle>& lhe,
                             const std::vector<double>& points = {},
                             EWOrder order = EWOrder::WeakNLOHO) const;

  // Weak LO -> NLOHO at the SAME mixing angle. Multiply these factors by
  // weight_sthw2_new, which already supplies the mixing-angle variation.
  // Uses the raw angular/rate coefficients, avoiding a ratio of clipped legacy
  // weights. InvalidPolicy applies to the correction as a whole.
  Result EvaluateWeakCorrection(const Event& event, double s2eff) const;
  double WeakCorrection(const Event& event, double s2eff) const;
  double WeakCorrection(const std::vector<Particle>& lhe, double s2eff) const;
  std::vector<double> WeakCorrections(const Event& event,
                                    const std::vector<double>& points = {}) const;
  std::vector<double> WeakCorrections(const std::vector<Particle>& lhe,
                                    const std::vector<double>& points = {}) const;

  // SKFlatAnalyzer's LHE has ID(), Status(), Px(), Py(), Pz(), E().
  // Preserve GetLHEs() order, including incoming and intermediate particles.
  // No dependency on LHE.h is needed when building this standalone class.
  template <class LHE> static std::vector<Particle> Convert(const std::vector<LHE>& lhe) {
    std::vector<Particle> out;
    out.reserve(lhe.size());
    for (const auto& p : lhe)
      out.emplace_back(p.ID(), p.Status(), TLorentzVector(p.Px(), p.Py(), p.Pz(), p.E()));
    return out;
  }
  template <class LHE> Event MapEvent(const std::vector<LHE>& lhe) const {
    return MapEvent(Convert(lhe));
  }
  template <class LHE> Result Evaluate(const std::vector<LHE>& lhe, double s2eff,
                                      EWOrder order = EWOrder::WeakNLOHO) const {
    return Evaluate(Convert(lhe), s2eff, order);
  }
  template <class LHE> double Weight(const std::vector<LHE>& lhe, double s2eff,
                                    EWOrder order = EWOrder::WeakNLOHO) const {
    return Weight(Convert(lhe), s2eff, order);
  }
  template <class LHE> std::vector<double> Weights(const std::vector<LHE>& lhe,
      const std::vector<double>& points = {}, EWOrder order = EWOrder::WeakNLOHO) const {
    return Weights(Convert(lhe), points, order);
  }
  template <class LHE> double WeakCorrection(const std::vector<LHE>& lhe, double s2eff) const {
    return WeakCorrection(Convert(lhe), s2eff);
  }
  template <class LHE> std::vector<double> WeakCorrections(const std::vector<LHE>& lhe,
      const std::vector<double>& points = {}) const {
    return WeakCorrections(Convert(lhe), points);
  }

  const std::vector<int>& Points() const;
  const std::vector<double>& MassEdges() const;
  const std::vector<double>& PtEdges() const;
  const Options& GetOptions() const;
  const std::map<std::string, std::uint64_t>& Counts() const;
  void ResetCounts() const;
  static const char* ChannelName(int channel);
  // Audit records use U/D/G indices for the explicitly selected *Channel3 modes.
  static const char* CalibrationChannelName(int channel, Mode mode);
  static Frame ParseFrame(const std::string& frame);
  static Mode ParseMode(const std::string& mode);
  static EWOrder ParseOrder(const std::string& order);
  static int PointCode(double s2eff);

private:
  Result EvaluateImpl(const Event& event, double s2eff, EWOrder order, bool weakOnly) const;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

#endif
