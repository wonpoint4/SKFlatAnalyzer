#include "MiNNLOReweighter.h"

#include "TFile.h"
#include "TDirectory.h"
#include "TLeaf.h"
#include "TNamed.h"
#include "TTree.h"
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <algorithm>
#include <cmath>
#include <cctype>
#include <limits>
#include <set>
#include <sstream>
#include <tuple>

namespace {
using V = TLorentzVector;
using RW = MiNNLOReweighter;
using PT = boost::property_tree::ptree;
const int kReference = 23154;
const std::array<std::string, 10> kChannels{{"ug", "dg", "sg", "cg", "bg", "uu", "dd", "ss", "cc", "bb"}};
const std::array<int, 10> kChannel3{{0,1,1,0,1,2,2,2,2,2}};
const std::vector<std::string> kFrames{"CS", "recoil", "nat"};
const std::vector<std::string> kStoredModes{"global", "mass", "mass_pt", "mass_channel", "mass_pt_channel"};
const std::vector<std::string> kModes{"global", "mass", "mass_pt", "mass_channel", "mass_pt_channel", "mass_channel3", "mass_pt_channel3"};
bool channel3(RW::Mode mode) { return static_cast<int>(mode) >= 5; }
RW::Mode storageMode(RW::Mode mode) { return channel3(mode) ? static_cast<RW::Mode>(static_cast<int>(mode) - 2) : mode; }
RW::Mode runtimeMode(int mode, bool grouped) {
  return static_cast<RW::Mode>(grouped && mode >= 3 ? mode + 2 : mode);
}
const std::vector<std::string> kRoles{"baseline", "mixing", "weak", "sample_native", "native_minus_mixing",
                                      "zj_source", "zew_LO", "zew_HO", "sample_source"};
const std::vector<double> kMass{52.,57.,62.,66.,70.,73.,76.,78.,80.,82.,84.,86.,88.,89.5,90.6,91.6,
                               92.7,94.,96.,98.,100.,102.,104.,106.,109.,112.,116.,134.,152.,170.,250.,350.,500.};
const std::vector<double> kPt{0.,10.,20.,30.,40.,60.,100.,200.};

bool quark(int id) { return std::abs(id) >= 1 && std::abs(id) <= 5; }
double clamp(double x) { return std::max(-1., std::min(1., x)); }
bool finite(const V& p) {
  return std::isfinite(p.E()) && std::isfinite(p.Px()) && std::isfinite(p.Py()) && std::isfinite(p.Pz());
}
V boost(V p, const TVector3& beta) {
  if (beta.Mag2() < 1e-30) return p;
  if (!(beta.Mag2() < 1.)) throw RW::CalibrationError("non-timelike boost");
  p.Boost(-beta);
  return p;
}
V mapSystem(const V& p, const V& oldTotal, const V& newTotal) {
  return boost(boost(p, oldTotal.Vect() * (1. / oldTotal.E())), newTotal.Vect() * (-1. / newTotal.E()));
}
double rapidity(const V& p) {
  if (!finite(p) || p.E() <= 0.) throw RW::CalibrationError("undefined rapidity");
  double plus = p.E() + p.Pz(), minus = p.E() - p.Pz();
  if (plus > 0. && minus > 0.) return .5 * std::log(plus / minus);
  double tolerance = 4. * std::numeric_limits<float>::epsilon() * p.E() * p.E();
  if (p.Pt() > 0. && -tolerance <= p.M2() && p.M2() <= 0.) return std::asinh(p.Pz() / p.Pt());
  throw RW::CalibrationError("undefined rapidity");
}
double beamHardness(double y, const std::array<V, 3>& objects, int direction) {
  double total = 0.;
  for (const V& p : objects) {
    double delta = direction * (rapidity(p) - y);
    total += std::sqrt(std::max(0., p.M2()) + p.Pt() * p.Pt()) * (delta >= 0. ? 1. : std::exp(delta));
  }
  return total;
}
double pairDistance(const V& a, const V& b, int idA, int idB, double radius) {
  double pa = a.Pt() * a.Pt(), pb = b.Pt() * b.Pt();
  int softer = pa <= pb ? idA : idB;
  double scale = softer != 21 ? std::max(pa, pb) : std::min(pa, pb);
  double dp = std::atan2(std::sin(a.Phi() - b.Phi()), std::cos(a.Phi() - b.Phi()));
  double dy = rapidity(a) - rapidity(b);
  return scale * (dy * dy + dp * dp) / (radius * radius);
}
int ffParent(int a, int b) {
  if (a == 21 && b == 21) return 21;
  if (a == 21 && quark(b)) return b;
  if (b == 21 && quark(a)) return a;
  if (quark(a) && a == -b) return 21;
  return 0;
}
int beamParent(int beam, int emitted) {
  if (emitted == 21) return beam == 21 || quark(beam) ? beam : 0;
  if (quark(emitted)) {
    if (beam == 21) return -emitted;
    if (beam == emitted) return 21;
  }
  return 0;
}
bool allowed(const std::array<int, 3>& f) {
  if (f[0] == 21) return quark(f[1]) && f[2] == f[1];
  if (f[1] == 21) return quark(f[0]) && f[2] == f[0];
  return quark(f[0]) && f[0] == -f[1] && f[2] == 21;
}
void projectFF(V& lp, V& lm, V& jet, const V& a, const V& b, int parent, int idA) {
  V boson = lp + lm, total = boson + a + b;
  double s = total.M2(), m2 = boson.M2();
  double parent2 = parent == 21 ? 0. : std::max(0., (idA != 21 ? a : b).M2());
  if (s <= 0. || m2 <= 0.) throw RW::CalibrationError("non-timelike final state");
  double root = std::sqrt(s);
  V rest = boost(a + b, total.Vect() * (1. / total.E()));
  double norm = rest.Vect().Mag();
  double discriminant = (s - m2 - parent2) * (s - m2 - parent2) - 4. * m2 * parent2;
  if (norm <= 0. || discriminant < -1e-8) throw RW::CalibrationError("no physical two-body projection");
  double magnitude = std::sqrt(std::max(0., discriminant)) / (2. * root);
  TVector3 axis = rest.Vect() * (magnitude / norm);
  V jetRest(axis, (s + parent2 - m2) / (2. * root));
  jet = boost(jetRest, total.Vect() * (-1. / total.E()));
  V newBoson = total - jet;
  lp = mapSystem(lp, boson, newBoson);
  lm = mapSystem(lm, boson, newBoson);
}
void projectISR(V& lp, V& lm, V& jet, const V& kept, const V& plus, const V& minus, int direction) {
  V total = lp + lm + kept;
  double denominator = 2. * plus.Dot(minus);
  if (denominator <= 0.) throw RW::CalibrationError("invalid incoming system");
  double fraction = total.M2() / denominator;
  if (!(fraction > 0. && fraction <= 1. + 1e-8)) throw RW::CalibrationError("unphysical incoming fraction");
  fraction = std::min(1., fraction);
  V target = direction == 1 ? fraction * plus + minus : plus + fraction * minus;
  lp = mapSystem(lp, total, target);
  lm = mapSystem(lm, total, target);
  jet = mapSystem(kept, total, target);
}
struct Candidate {
  double distance, hardness;
  int tie, emitted, kept, direction;
  std::string kind;
  std::array<int, 3> flavors;
  bool operator<(const Candidate& b) const {
    return std::tie(distance, tie, hardness, kind, flavors, emitted, kept, direction) <
           std::tie(b.distance, b.tie, b.hardness, b.kind, b.flavors, b.emitted, b.kept, b.direction);
  }
};

double recoilCos(const V& lm, const V& lp, const V& jet, int pid) {
  V q = lm + lp;
  double m2 = q.M2(), dl = q.Dot(lm), dj = q.Dot(jet);
  if (m2 <= 0. || pid == 0) return std::numeric_limits<double>::quiet_NaN();
  double nl = dl * dl / m2 - lm.M2(), nj = dj * dj / m2 - jet.M2();
  if (nl <= 0. || nj <= 0.) return std::numeric_limits<double>::quiet_NaN();
  double c = (pid > 0 ? 1. : -1.) * (lm.Dot(jet) - dl * dj / m2) / (std::sqrt(nl) * std::sqrt(nj));
  if (!std::isfinite(c) || std::abs(c) > 1. + 1e-7) return std::numeric_limits<double>::quiet_NaN();
  return clamp(c);
}
int flavorIndex(int pid) {
  switch (std::abs(pid)) { case 2: return 0; case 1: return 1; case 3: return 2; case 4: return 3; case 5: return 4; }
  return -1;
}
RW::Event mapEvent(const std::vector<RW::Particle>& particles, double radius) {
  RW::Event event;
  auto fail = [&](const std::string& why) { event.valid = false; event.status = why; return event; };
  std::vector<int> positive, negative, incoming, final;
  for (std::size_t i = 0; i < particles.size(); ++i) {
    const auto& p = particles[i];
    if (p.status < 0) incoming.push_back(static_cast<int>(i));
    if (p.status == 1 && (quark(p.pid) || p.pid == 21)) final.push_back(static_cast<int>(i));
    if (p.status == 1 && (std::abs(p.pid) == 11 || std::abs(p.pid) == 13 || std::abs(p.pid) == 15)) // Added (|| std::abs(p.pid) == 15)
      (p.pid < 0 ? positive : negative).push_back(static_cast<int>(i));
  }
  V originalPlus, originalMinus;
  double bestMass = -1.;
  for (int i : positive) for (int j : negative) {
    double mass = (particles[i].p4 + particles[j].p4).M();
    if (mass > bestMass) { bestMass = mass; originalPlus = particles[i].p4; originalMinus = particles[j].p4; }
  }
  if (bestMass == -1.) return fail("missing_leptons");
  if (incoming.size() != 2) return fail("missing_beams");
  V beams[2]{particles[incoming[0]].p4, particles[incoming[1]].p4};
  int ids[2]{particles[incoming[0]].pid, particles[incoming[1]].pid};
  bool zero = true;
  for (const V& b : beams) zero = zero && b.E() == 0. && b.Px() == 0. && b.Py() == 0. && b.Pz() == 0.;
  if (zero) {
    V total;
    for (const auto& p : particles) if (p.status == 1) {
      if (!finite(p.p4)) return fail("missing_beams");
      total += p.p4;
    }
    double ep = .5 * (total.E() + total.Pz()), em = .5 * (total.E() - total.Pz());
    if (!(std::isfinite(ep + em) && ep > 0. && em > 0.)) return fail("missing_beams");
    beams[0].SetPxPyPzE(0., 0., ep, ep);
    beams[1].SetPxPyPzE(0., 0., -em, em);
  } else if (beams[0].Pz() < beams[1].Pz()) {
    std::swap(beams[0], beams[1]); std::swap(ids[0], ids[1]);
  }
  if (final.empty()) return fail("no_parton");
  if (final.size() > 2) return fail("too_many_partons");
  event.plus = originalPlus; event.minus = originalMinus;
  if (final.size() == 1) {
    event.jet = particles[final[0]].p4;
    event.jetPid = particles[final[0]].pid;
    event.bornFlavors = {{ids[0], ids[1], event.jetPid}};
    event.merge = "NONE";
  } else {
    const int i1 = final[0], i2 = final[1];
    const auto& a = particles[i1]; const auto& b = particles[i2];
    const std::array<V, 3> objects{{a.p4, b.p4, originalPlus + originalMinus}};
    std::vector<Candidate> candidates;
    auto add = [&](double d, const std::string& kind, std::array<int, 3> f,
                   int emitted, int kept, int direction, double hardness) {
      if (!allowed(f)) return;
      if (!std::isfinite(d) || !std::isfinite(hardness)) throw RW::CalibrationError("invalid distance");
      candidates.push_back(Candidate{d, hardness, emitted == i2 ? 0 : 1, emitted, kept, direction, kind, f});
    };
    try {
      int parent = ffParent(a.pid, b.pid);
      if (parent) add(pairDistance(a.p4, b.p4, a.pid, b.pid, radius), "FF", {{ids[0], ids[1], parent}}, i2, -1, 0, 0.);
      for (int emittedLeg = 0; emittedLeg < 2; ++emittedLeg) {
        int emitted = final[emittedLeg], kept = final[1 - emittedLeg];
        const auto& p = particles[emitted];
        for (int beam = 0; beam < 2; ++beam) {
          int parentId = beamParent(ids[beam], p.pid);
          if (!parentId) continue;
          int direction = beam == 0 ? 1 : -1;
          std::array<int, 3> f{{ids[0], ids[1], particles[kept].pid}};
          f[beam] = parentId;
          double hardness = beamHardness(rapidity(p.p4), objects, direction);
          double pt2 = p.p4.Pt() * p.p4.Pt();
          double distance = p.pid != 21 ? std::max(pt2, hardness * hardness) : std::min(pt2, hardness * hardness);
          add(distance, beam == 0 ? "BEAM+" : "BEAM-", f, emitted, kept, direction, hardness);
        }
      }
    } catch (const RW::CalibrationError&) { return fail("invalid_kinematics"); }
    if (candidates.empty()) return fail("no_allowed_history");
    std::sort(candidates.begin(), candidates.end());
    bool projected = false;
    for (const auto& c : candidates) {
      V lp = originalPlus, lm = originalMinus, jet;
      try {
        if (c.kind == "FF") projectFF(lp, lm, jet, a.p4, b.p4, c.flavors[2], a.pid);
        else projectISR(lp, lm, jet, particles[c.kept].p4, beams[0], beams[1], c.direction);
      } catch (const RW::CalibrationError&) { continue; }
      event.plus = lp; event.minus = lm; event.jet = jet; event.jetPid = c.flavors[2];
      event.bornFlavors = c.flavors; event.merge = c.kind; event.emittedIndex = c.emitted;
      projected = true;
      break;
    }
    if (!projected) return fail("unphysical_projection");
  }
  V total = event.plus + event.minus + event.jet;
  double ep = .5 * (total.E() + total.Pz()), em = .5 * (total.E() - total.Pz());
  if (!(std::isfinite(ep) && std::isfinite(em) && ep > 0. && em > 0.)) return fail("invalid_kinematics");
  V p1(0., 0., ep, ep), p2(0., 0., -em, em), axis1, axis2;
  int f1 = event.bornFlavors[0], f2 = event.bornFlavors[1], jetId = event.jetPid;
  int beamSign = 0, sign1 = 0, sign2 = 0;
  if (f1 == -f2 && quark(f1) && jetId == 21) {
    event.channel = flavorIndex(f1) + 5;
    beamSign = f1 > 0 ? 1 : -1;
    axis1 = f1 > 0 ? p1 : p2; axis2 = f1 > 0 ? p2 : p1;
    sign1 = 1; sign2 = -1;
  } else if (quark(jetId) && ((f1 == jetId && f2 == 21) || (f2 == jetId && f1 == 21))) {
    event.channel = flavorIndex(jetId);
    sign1 = jetId > 0 ? 1 : -1; sign2 = -sign1;
    beamSign = f1 == jetId ? sign1 : -sign1;
    axis1 = f1 == jetId ? p1 : p2; axis2 = event.jet;
  } else return fail("unmapped_axes");
  V originalPair = originalPlus + originalMinus;
  event.mass = originalPair.M(); event.pt = originalPair.Pt();
  double originalM2 = originalPair.M2();
  double norm = originalM2 > 0. ? std::pow(originalPair.Dot(originalMinus), 2) / originalM2 - originalMinus.M2() : -1.;
  if (originalM2 > 0. && norm > 0.) {
    double denom = 2. * std::sqrt(norm * (originalM2 + originalPair.Pt() * originalPair.Pt()));
    double c = beamSign * clamp(2. * (originalMinus.Pz() * originalPlus.E() - originalMinus.E() * originalPlus.Pz()) / denom);
    if (std::isfinite(c)) event.kernels[0] = RW::Kernel(1. + c*c, .5 * (1. - 3.*c*c), c);
  }
  double recoil = recoilCos(event.minus, event.plus, event.jet, jetId);
  if (std::isfinite(recoil)) event.kernels[1] = RW::Kernel(1. + recoil*recoil, .5 * (1. - 3.*recoil*recoil), jetId == 21 ? 0. : recoil);
  V q = event.plus + event.minus;
  double m2 = q.M2(), d1 = q.Dot(axis1), d2 = q.Dot(axis2), dl = q.Dot(event.minus);
  if (m2 > 0.) {
    double n1 = d1*d1/m2 - axis1.M2(), n2 = d2*d2/m2 - axis2.M2(), nl = dl*dl/m2 - event.minus.M2();
    if (std::min({n1, n2, nl, d1, d2}) > 0.) {
      double c1 = sign1 * (d1*dl/m2 - axis1.Dot(event.minus)) / std::sqrt(n1*nl);
      double c2 = sign2 * (d2*dl/m2 - axis2.Dot(event.minus)) / std::sqrt(n2*nl);
      double t = sign1*sign2 * (d1*d2/m2 - axis1.Dot(axis2)) / std::sqrt(n1*n2);
      if (std::isfinite(c1) && std::isfinite(c2) && std::isfinite(t) && std::max({std::abs(c1), std::abs(c2), std::abs(t)}) <= 1. + 1e-7) {
        c1 = clamp(c1); c2 = clamp(c2); t = clamp(t);
        double rho = d1*d1 / (d1*d1 + d2*d2), mean = rho*c1*c1 + (1. - rho)*c2*c2;
        event.geometry = {{c1, c2, rho, t}};
        event.kernels[2] = RW::Kernel(1. + mean, .5 * (1. - 3.*mean), rho*c1 + (1. - rho)*c2);
      }
    }
  }
  event.valid = true; event.status = "ok";
  return event;
}

std::string lower(std::string text) {
  std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return text;
}
template <class T> std::vector<T> arrayValue(const PT& json, const std::string& key) {
  std::vector<T> result;
  for (const auto& item : json.get_child(key)) result.push_back(item.second.get_value<T>());
  return result;
}
} // namespace

struct MiNNLOReweighter::Impl {
  struct Cell {
    bool present = false;
    std::array<double, 3> value{{0., 0., 0.}};
    std::array<bool, 3> valid{{false, false, false}};
    int fallback = -1;
  };
  struct Table { bool present = false; std::vector<Cell> cells; };
  Options options;
  double radius = .4;
  std::vector<int> points;
  std::vector<double> massEdges, ptEdges;
  std::vector<Table> tables;
  std::vector<Fallback> fallbackRows;
  mutable std::map<std::string, std::uint64_t> counts;

  std::size_t cellIndex(Mode mode, int m, int pt, int channel) const {
    const int nm = static_cast<int>(massEdges.size()) + 1, np = static_cast<int>(ptEdges.size()) + 1;
    const int nc = channel3(mode) ? 3 : 10;
    if (m < 0 || m >= nm || pt < 0 || pt >= np || channel < 0 || channel >= nc)
      throw std::invalid_argument("Calibration cell index out of range");
    switch (storageMode(mode)) {
      case Mode::Global: return 0;
      case Mode::Mass: return m;
      case Mode::MassPt: return m * np + pt;
      case Mode::MassChannel: return m * nc + channel;
      case Mode::MassPtChannel: return (m * np + pt) * nc + channel;
      default: throw std::invalid_argument("Invalid correction mode");
    }
  }
  std::size_t rowIndex(Mode mode, int m, int pt, int channel) const {
    bool keepMass = mode != Mode::Global;
    Mode stored = storageMode(mode);
    bool keepPt = stored == Mode::MassPt || stored == Mode::MassPtChannel;
    bool keepChannel = stored == Mode::MassChannel || stored == Mode::MassPtChannel;
    if ((!keepMass && m != -1) || (!keepPt && pt != -1) || (!keepChannel && channel != -1))
      throw std::invalid_argument("Calibration has nonempty absent axes");
    return cellIndex(mode, keepMass ? m : 0, keepPt ? pt : 0, keepChannel ? channel : 0);
  }
  std::size_t tableIndex(int role, int pointIndex, Mode mode) const {
    return (role * points.size() + pointIndex) * 7 + static_cast<int>(mode);
  }
  int pointIndex(int point) const {
    auto it = std::find(points.begin(), points.end(), point);
    if (it == points.end()) throw std::invalid_argument("Point is absent from calibration: " + std::to_string(point));
    return static_cast<int>(it - points.begin());
  }
  Table& table(int role, int point, Mode mode) {
    Table& t = tables.at(tableIndex(role, pointIndex(point), mode));
    if (t.cells.empty()) t.cells.resize(cellIndex(mode, massEdges.size(), ptEdges.size(), channel3(mode) ? 2 : 9) + 1);
    return t;
  }
  double parameter(int role, int point, Mode mode, int component, int m, int pt, int channel,
                   std::set<int>* used = nullptr) const {
    const Table& t = tables.at(tableIndex(role, pointIndex(point), mode));
    std::string key = kRoles[role] + "/" + std::to_string(point) + "/" + kFrames[static_cast<int>(options.frame)] + "/" + kModes[static_cast<int>(mode)];
    if (!t.present) throw CalibrationError("missing_table:" + key);
    if (channel3(mode)) channel = kChannel3.at(channel);
    const Cell& cell = t.cells.at(cellIndex(mode, m, pt, channel));
    if (!cell.present || !cell.valid.at(component)) throw CalibrationError("invalid_cell:" + key);
    if (!std::isfinite(cell.value[component])) throw CalibrationError("nonfinite_calibration");
    if (used && cell.fallback >= 0) used->insert(cell.fallback);
    return cell.value[component];
  }
  template <class T> static void branch(TTree* tree, const std::string& name, T* address, const char* type) {
    auto leaf = tree->GetLeaf(name.c_str());
    if (!leaf || std::string(leaf->GetTypeName()) != type)
      throw std::invalid_argument("Missing or mistyped calibration branch: " + name);
    tree->SetBranchStatus(name.c_str(), 1);
    if (tree->SetBranchAddress(name.c_str(), address) < 0)
      throw std::invalid_argument("Cannot bind calibration branch: " + name);
  }
  Impl(const std::string& path, const Options& opts) : options(opts) {
    if (static_cast<int>(options.frame) < 0 || static_cast<int>(options.frame) > 2)
      throw std::invalid_argument("Unknown frame");
    for (Mode m : {options.rate, options.a0, options.a4})
      if (static_cast<int>(m) < -1 || static_cast<int>(m) > 6) throw std::invalid_argument("Unknown correction mode");
    if (options.onInvalid != InvalidPolicy::Throw && options.onInvalid != InvalidPolicy::Unity)
      throw std::invalid_argument("Unknown invalid-event policy");
    TDirectory::TContext context;
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
    if (!file || file->IsZombie()) throw std::invalid_argument("Cannot open calibration: " + path);
    auto named = dynamic_cast<TNamed*>(file->Get("configuration"));
    if (!named) throw std::invalid_argument("Missing calibration configuration");
    PT json;
    std::istringstream stream(named->GetTitle());
    boost::property_tree::read_json(stream, json);
    std::string schema = json.get<std::string>("schema");
    bool diagnostic = options.allowDiagnostic && json.get<bool>("diagnostic.diagnostic_only", false);
    if (schema != "minnlo_event_transfer_v1" && schema != "minnlo_event_transfer_runtime_v1" &&
        !(diagnostic && (schema == "minnlo_event_transfer_sizecheck_v1" || schema == "minnlo_event_transfer_runtime_sizecheck_v1")))
      throw std::invalid_argument("Incompatible refined calibration schema");
    massEdges = arrayValue<double>(json, "mass_edges"); ptEdges = arrayValue<double>(json, "pt_edges");
    if (json.get<int>("reference") != kReference || massEdges != kMass || ptEdges != kPt ||
        arrayValue<std::string>(json, "channels") != std::vector<std::string>(kChannels.begin(), kChannels.end()) ||
        arrayValue<std::string>(json, "frames") != kFrames || arrayValue<std::string>(json, "modes") != kStoredModes ||
        arrayValue<std::string>(json, "roles") != kRoles)
      throw std::invalid_argument("Incompatible refined calibration axes or roles");
    radius = json.get<double>("cluster_R");
    if (!std::isfinite(radius) || radius <= 0.) throw std::invalid_argument("Invalid flavor-kT radius");
    points = arrayValue<int>(json, "points");
    std::set<int> unique;
    for (int point : points) if (PointCode(point) != point || !unique.insert(point).second)
      throw std::invalid_argument("Invalid or duplicate calibration point");
    if (!unique.count(kReference)) throw std::invalid_argument("Calibration lacks reference point");
    tables.resize(3 * points.size() * 7);
    std::set<int> selected;
    for (Mode mode : {options.rate, options.a0, options.a4}) if (mode != Mode::Off) selected.insert(static_cast<int>(mode));
    if (selected.empty()) return;
    loadBank(file.get(),json,selected,false);
    loadBank(file.get(),json,selected,true);
  }
  void loadBank(TFile* file, const PT& json, const std::set<int>& selected, bool grouped) {
    std::set<int> bankModes;
    for (int mode : selected) if (channel3(static_cast<Mode>(mode)) == grouped) bankModes.insert(mode);
    if (bankModes.empty()) return;
    const char* treeName = grouped ? "calibration_channel3" : "calibration";
    const char* auditName = grouped ? "fallbacks_channel3" : "fallbacks";
    if (grouped) {
      if (json.get<std::string>("channel3.schema", "") != "minnlo_channel3_v1" ||
          arrayValue<std::string>(json,"channel3.channels") != std::vector<std::string>{"U","D","G"} ||
          arrayValue<int>(json,"channel3.channel10_to_channel3") != std::vector<int>(kChannel3.begin(),kChannel3.end()) ||
          arrayValue<std::string>(json,"channel3.members.U") != std::vector<std::string>{"ug","cg"} ||
          arrayValue<std::string>(json,"channel3.members.D") != std::vector<std::string>{"dg","sg","bg"} ||
          arrayValue<std::string>(json,"channel3.members.G") != std::vector<std::string>{"uu","dd","ss","cc","bb"} ||
          arrayValue<std::string>(json,"channel3.modes") != std::vector<std::string>{"mass_channel","mass_pt_channel"} ||
          arrayValue<std::string>(json,"channel3.shared_modes") != std::vector<std::string>{"global","mass","mass_pt"} ||
          json.get<std::string>("channel3.tree", "") != treeName || json.get<std::string>("channel3.fallback_tree", "") != auditName)
        throw std::invalid_argument("Missing/incompatible channel3 calibration; regenerate from source moments");
    }
    auto tree = dynamic_cast<TTree*>(file->Get(treeName));
    if (!tree) throw std::invalid_argument("Missing calibration tree");
    int role, point, frame, mode, m, pt, channel;
    std::array<int, 3> valid;
    std::array<double, 3> values;
    tree->SetBranchStatus("*", 0);
    branch(tree, "role", &role, "Int_t"); branch(tree, "point", &point, "Int_t");
    branch(tree, "frame", &frame, "Int_t"); branch(tree, "mode", &mode, "Int_t");
    branch(tree, "mbin", &m, "Int_t"); branch(tree, "ptbin", &pt, "Int_t"); branch(tree, "channel", &channel, "Int_t");
    for (int i = 0; i < 3; ++i) {
      branch(tree, "value" + std::to_string(i), &values[i], "Double_t");
      branch(tree, "valid" + std::to_string(i), &valid[i], "Int_t");
    }
    for (Long64_t row = 0; row < tree->GetEntries(); ++row) {
      if (tree->GetEntry(row) <= 0) throw std::invalid_argument("Cannot read calibration row");
      if (grouped && mode != 3 && mode != 4) throw std::invalid_argument("Invalid mode in channel3 table");
      Mode apiMode = runtimeMode(mode,grouped);
      if (frame != static_cast<int>(options.frame) || role > 2 || !bankModes.count(static_cast<int>(apiMode))) continue;
      if (role < 0) throw std::invalid_argument("Invalid calibration role");
      Table& t = table(role, point, apiMode);
      Cell& cell = t.cells.at(rowIndex(apiMode, m, pt, channel));
      if (cell.present) throw std::invalid_argument("Duplicate refined calibration cell");
      cell.present = true; cell.value = values;
      for (int i = 0; i < 3; ++i) cell.valid[i] = valid[i] != 0;
      t.present = true;
    }
    tree->ResetBranchAddresses();
    if (!json.get<bool>("low_stat_fallback.enabled", false)) return;
    std::string policy = json.get<std::string>("low_stat_fallback.schema");
    if ((policy != "minnlo_low_stat_fallback_v1" && policy != "minnlo_low_stat_fallback_v2") ||
        arrayValue<std::string>(json, "low_stat_fallback.kinds") != std::vector<std::string>{"flavor", "pt_pool", "unresolved"})
      throw std::invalid_argument("Incompatible low-statistics fallback policy");
    auto auditRows = json.get<Long64_t>(grouped ? "channel3.audit_rows" : "low_stat_fallback.audit_rows", 0);
    if (!auditRows) return;
    auto audit = dynamic_cast<TTree*>(file->Get(auditName));
    if (!audit || audit->GetEntries() != auditRows) throw std::invalid_argument("Missing/incomplete fallback audit");
    int kind, sourceMode, sourceChannel;
    audit->SetBranchStatus("*", 0);
    branch(audit, "role", &role, "Int_t"); branch(audit, "point", &point, "Int_t");
    branch(audit, "frame", &frame, "Int_t"); branch(audit, "mode", &mode, "Int_t");
    branch(audit, "mbin", &m, "Int_t"); branch(audit, "ptbin", &pt, "Int_t"); branch(audit, "channel", &channel, "Int_t");
    branch(audit, "kind", &kind, "Int_t"); branch(audit, "source_mode", &sourceMode, "Int_t");
    branch(audit, "source_channel", &sourceChannel, "Int_t");
    for (Long64_t row = 0; row < audit->GetEntries(); ++row) {
      if (audit->GetEntry(row) <= 0) throw std::invalid_argument("Cannot read fallback row");
      if (grouped && mode != 3 && mode != 4) throw std::invalid_argument("Invalid mode in channel3 audit");
      Mode apiMode = runtimeMode(mode,grouped);
      if (frame != static_cast<int>(options.frame) || role > 2 || !bankModes.count(static_cast<int>(apiMode)) || kind >= 2) continue;
      if (role < 0 || kind < 0 || sourceMode < 0 || sourceMode >= 5 || sourceChannel < -1 || sourceChannel >= (grouped ? 3 : 10))
        throw std::invalid_argument("Invalid fallback audit row");
      Cell& cell = table(role, point, apiMode).cells.at(rowIndex(apiMode, m, pt, channel));
      if (cell.fallback >= 0) throw std::invalid_argument("Duplicate fallback audit cell");
      Fallback record;
      record.role = role; record.point = point; record.mode = apiMode;
      record.mbin = m; record.ptbin = pt; record.channel = channel; record.kind = kind;
      record.sourceMode = runtimeMode(sourceMode,grouped); record.sourceChannel = sourceChannel;
      cell.fallback = static_cast<int>(fallbackRows.size()); fallbackRows.push_back(record);
    }
    audit->ResetBranchAddresses();
  }
};

MiNNLOReweighter::MiNNLOReweighter(const std::string& file) : MiNNLOReweighter(file, Options{}) {}
MiNNLOReweighter::MiNNLOReweighter(const std::string& file, const Options& options) : impl_(new Impl(file, options)) {}
MiNNLOReweighter::~MiNNLOReweighter() = default;
MiNNLOReweighter::MiNNLOReweighter(MiNNLOReweighter&&) noexcept = default;
MiNNLOReweighter& MiNNLOReweighter::operator=(MiNNLOReweighter&&) noexcept = default;

MiNNLOReweighter::Event MiNNLOReweighter::MapEvent(const std::vector<Particle>& lhe) const {
  return mapEvent(lhe, impl_->radius);
}
MiNNLOReweighter::Result MiNNLOReweighter::Evaluate(const std::vector<Particle>& lhe, double s2eff, EWOrder order) const {
  int point = PointCode(s2eff);
  impl_->pointIndex(point);
  const auto& opts = impl_->options;
  if ((order == EWOrder::WeakLO && point == kReference) || (opts.rate == Mode::Off && opts.a0 == Mode::Off && opts.a4 == Mode::Off))
    return Evaluate(Event{}, point, order);
  return Evaluate(MapEvent(lhe), point, order);
}
MiNNLOReweighter::Result MiNNLOReweighter::Evaluate(const Event& event, double s2eff, EWOrder order) const {
  return EvaluateImpl(event, s2eff, order, false);
}
MiNNLOReweighter::Result MiNNLOReweighter::EvaluateImpl(const Event& event, double s2eff, EWOrder order, bool weakOnly) const {
  int point = PointCode(s2eff);
  impl_->pointIndex(point);
  if (order != EWOrder::WeakLO && order != EWOrder::WeakNLOHO) throw std::invalid_argument("Unknown EW order");
  const auto& o = impl_->options;
  Result result; result.point = point;
  if ((order == EWOrder::WeakLO && point == kReference) || (o.rate == Mode::Off && o.a0 == Mode::Off && o.a4 == Mode::Off)) {
    result.status = "identity"; ++impl_->counts["identity"]; return result;
  }
  try {
    if (!event.valid) throw CalibrationError(event.status);
    if (!std::isfinite(event.mass) || !std::isfinite(event.pt)) throw CalibrationError("invalid_kinematics");
    if (event.pt < 0.) throw CalibrationError("invalid_pt");
    if (event.channel < 0 || event.channel >= 10) throw CalibrationError("invalid_channel");
    int m = static_cast<int>(std::upper_bound(impl_->massEdges.begin(), impl_->massEdges.end(), event.mass) - impl_->massEdges.begin());
    int pt = static_cast<int>(std::upper_bound(impl_->ptEdges.begin(), impl_->ptEdges.end(), event.pt) - impl_->ptEdges.begin());
    // Extend the nearest normal-bin coefficients into the flow regions.
    // Keep the original event kinematics and angular kernels unchanged.
    m = std::max(1, std::min(m, static_cast<int>(impl_->massEdges.size()) - 1));
    pt = std::max(1, std::min(pt, static_cast<int>(impl_->ptEdges.size()) - 1));
    std::set<int> used;
    auto parameter = [&](int role, int atPoint, Mode mode, int component, bool track) {
      return impl_->parameter(role, atPoint, mode, component, m, pt, event.channel, track ? &used : nullptr);
    };
    if (o.rate != Mode::Off) {
      if (!weakOnly) result.rate = parameter(1, point, o.rate, 0, true);
      if (order == EWOrder::WeakNLOHO) result.rate *= parameter(2, point, o.rate, 0, true);
    }
    if (o.a0 != Mode::Off || o.a4 != Mode::Off) {
      result.A0 = parameter(0, kReference, o.a0 != Mode::Off ? o.a0 : o.a4, 1, false);
      result.A4 = parameter(0, kReference, o.a4 != Mode::Off ? o.a4 : o.a0, 2, false);
      double* shifts[2]{&result.deltaA0, &result.deltaA4};
      Mode modes[2]{o.a0, o.a4};
      for (int i = 0; i < 2; ++i) if (modes[i] != Mode::Off) {
        double mixing = parameter(1, point, modes[i], i + 1, true);
        if (weakOnly) {
          // Use the LO angular kernel at this point as the denominator,
          // rather than applying the reference -> point mixing shift again.
          (i == 0 ? result.A0 : result.A4) += mixing;
        } else *shifts[i] = mixing;
        if (order == EWOrder::WeakNLOHO) *shifts[i] += parameter(2, point, modes[i], i + 1, true);
      }
      const auto& kernel = event.kernels.at(static_cast<int>(o.frame));
      if (!kernel.valid) throw CalibrationError("missing_frame_axis");
      double old = kernel.b + result.A0 * kernel.b0 + result.A4 * kernel.b4;
      double next = old + result.deltaA0 * kernel.b0 + result.deltaA4 * kernel.b4;
      if (weakOnly && (!std::isfinite(old) || !std::isfinite(next) || std::min(old, next) <= 1e-12))
        throw CalibrationError("nonphysical_angular_kernel");
      if (!std::isfinite(old) || !std::isfinite(next) || std::min(old, next) <= 1e-12){
        if(!std::isfinite(old)) std::cout<<"1st one is problematic"<<std::endl;
        else if(!std::isfinite(next)) std::cout<<"2nd one is problematic"<<std::endl;
        else std::cout<<"3rd one is problematic, sin2w = "<<s2eff<<", order = "<<(order == EWOrder::WeakLO? "WeakLO": "WeakNLO")<<", old = "<<old<<", next = "<<next<<std::endl;
      }
      //if (!std::isfinite(old) || !std::isfinite(next) || std::min(old, next) <= 1e-12)
      //throw CalibrationError("nonphysical_angular_kernel");
      result.angular = next / old;
    }
    result.factor = result.rate * result.angular;
    if(!weakOnly && result.factor < 0.) result.factor = 1e-5;
    if(!weakOnly && result.factor > 2.) result.factor = 2. - 1e-5;
    if (!std::isfinite(result.factor) || result.factor <= 0.) throw CalibrationError("nonphysical_weight");
    result.status = "applied"; ++impl_->counts[weakOnly ? "weak_applied" : "applied"];
    std::set<int> kinds;
    for (int index : used) { result.fallbacks.push_back(impl_->fallbackRows[index]); kinds.insert(impl_->fallbackRows[index].kind); }
    if (!used.empty()) ++impl_->counts["low_stat_fallback_events"];
    if (kinds.count(0)) ++impl_->counts["low_stat_flavor_events"];
    if (kinds.count(1)) ++impl_->counts["low_stat_pt_pool_events"];
    return result;
  } catch (const CalibrationError& error) {
    std::string why = error.what(); ++impl_->counts[why.substr(0, why.find(':'))];
    if (o.onInvalid == InvalidPolicy::Throw) throw;
    result = Result{}; result.point = point; result.status = why; return result;
  }
}
double MiNNLOReweighter::Weight(const std::vector<Particle>& lhe, double point, EWOrder order) const {
  return Evaluate(lhe, point, order).factor;
}
double MiNNLOReweighter::Weight(const Event& event, double point, EWOrder order) const {
  return Evaluate(event, point, order).factor;
}
std::vector<double> MiNNLOReweighter::Weights(const std::vector<Particle>& lhe, const std::vector<double>& requested, EWOrder order) const {
  std::vector<double> points = requested;
  if (points.empty()) points.assign(impl_->points.begin(), impl_->points.end());
  bool identity = impl_->options.rate == Mode::Off && impl_->options.a0 == Mode::Off && impl_->options.a4 == Mode::Off;
  bool onlyReference = true;
  for (double point : points) { impl_->pointIndex(PointCode(point)); onlyReference = onlyReference && PointCode(point) == kReference; }
  Event event;
  if (!(identity || (order == EWOrder::WeakLO && onlyReference))) event = MapEvent(lhe);
  std::vector<double> weights; weights.reserve(points.size());
  for (double point : points) weights.push_back(Weight(event, point, order));
  return weights;
}
const std::vector<int>& MiNNLOReweighter::Points() const { return impl_->points; }
MiNNLOReweighter::Result MiNNLOReweighter::EvaluateWeakCorrection(const Event& event, double s2eff) const {
  return EvaluateImpl(event, s2eff, EWOrder::WeakNLOHO, true);
}
double MiNNLOReweighter::WeakCorrection(const Event& event, double s2eff) const {
  return EvaluateWeakCorrection(event, s2eff).factor;
}
double MiNNLOReweighter::WeakCorrection(const std::vector<Particle>& lhe, double s2eff) const {
  return WeakCorrections(lhe, {s2eff}).front();
}
std::vector<double> MiNNLOReweighter::WeakCorrections(const Event& event, const std::vector<double>& requested) const {
  std::vector<double> points = requested;
  if (points.empty()) points.assign(impl_->points.begin(), impl_->points.end());
  for (double point : points) impl_->pointIndex(PointCode(point));
  std::vector<double> weights; weights.reserve(points.size());
  for (double point : points) weights.push_back(WeakCorrection(event, point));
  return weights;
}
std::vector<double> MiNNLOReweighter::WeakCorrections(const std::vector<Particle>& lhe, const std::vector<double>& requested) const {
  // Check point availability before mapping. Explicit points also define the
  // output order, independently of the calibration file's Points() order.
  for (double point : requested) impl_->pointIndex(PointCode(point));
  const auto& o = impl_->options;
  bool identity = o.rate == Mode::Off && o.a0 == Mode::Off && o.a4 == Mode::Off;
  return WeakCorrections(identity ? Event{} : MapEvent(lhe), requested);
}
const std::vector<double>& MiNNLOReweighter::MassEdges() const { return impl_->massEdges; }
const std::vector<double>& MiNNLOReweighter::PtEdges() const { return impl_->ptEdges; }
const MiNNLOReweighter::Options& MiNNLOReweighter::GetOptions() const { return impl_->options; }
const std::map<std::string, std::uint64_t>& MiNNLOReweighter::Counts() const { return impl_->counts; }
void MiNNLOReweighter::ResetCounts() const { impl_->counts.clear(); }
const char* MiNNLOReweighter::ChannelName(int channel) { return channel >= 0 && channel < 10 ? kChannels[channel].c_str() : "invalid"; }
const char* MiNNLOReweighter::CalibrationChannelName(int channel, Mode mode) {
  static const char* grouped[] = {"U","D","G"};
  return channel3(mode) ? (channel >= 0 && channel < 3 ? grouped[channel] : "invalid") : ChannelName(channel);
}
MiNNLOReweighter::Frame MiNNLOReweighter::ParseFrame(const std::string& value) {
  std::string s = lower(value);
  if (s == "cs") return Frame::CS;
  if (s == "recoil") return Frame::Recoil;
  if (s == "nat" || s == "natural") return Frame::Natural;
  throw std::invalid_argument("Unknown frame: " + value);
}
MiNNLOReweighter::Mode MiNNLOReweighter::ParseMode(const std::string& value) {
  std::string s = lower(value); std::replace(s.begin(), s.end(), '-', '_');
  if (s == "off" || s == "none") return Mode::Off;
  if (s == "m") s = "mass";
  if (s == "mpt") s = "mass_pt";
  if (s == "mch") s = "mass_channel";
  if (s == "mptch") s = "mass_pt_channel";
  if (s == "mass_channel10") s = "mass_channel";
  if (s == "mass_pt_channel10") s = "mass_pt_channel";
  for (int i = 0; i < 7; ++i) if (s == kModes[i]) return static_cast<Mode>(i);
  throw std::invalid_argument("Unknown correction mode: " + value);
}
MiNNLOReweighter::EWOrder MiNNLOReweighter::ParseOrder(const std::string& value) {
  std::string s = lower(value);
  if (s == "lo" || s == "weaklo") return EWOrder::WeakLO;
  if (s == "nloho" || s == "weaknloho") return EWOrder::WeakNLOHO;
  throw std::invalid_argument("Unknown EW order: " + value);
}
int MiNNLOReweighter::PointCode(double value) {
  double code = value >= 1. ? value : value * 100000.;
  if (!std::isfinite(code) || code < 1. || code > 100000.) throw std::invalid_argument("Invalid s2eff point");
  int nearest = static_cast<int>(std::llround(code));
  if (std::abs(code - nearest) > 1e-8 ||
      !(nearest == kReference || (nearest >= 22150 && nearest <= 24150 && (nearest - 22150) % 100 == 0)))
    throw std::invalid_argument("s2eff must be one of the configured 22 discrete points");
  return nearest;
}
