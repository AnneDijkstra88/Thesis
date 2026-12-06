// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file RadialFlowSpeciesCovLayout.h
/// \brief Species stacks, pT grid and flat bootstrap-array layout shared by the
///        radialFlowSpeciesCov task and its offline macros (header-only, no O2 dependencies).
/// \author Somadutta Bhatta

#ifndef PWGCF_EBYEFLUCTUATIONS_CORE_RADIALFLOWSPECIESCOVLAYOUT_H_
#define PWGCF_EBYEFLUCTUATIONS_CORE_RADIALFLOWSPECIESCOVLAYOUT_H_

#include <array>
#include <cstdint>
#include <string>

namespace o2::analysis::rfsc
{

// ---- species ------------------------------------------------------------------
// 2D stack (first KNSp2D species): charged hadrons and the identified hadrons; they enter the
// two-dimensional sums NN (species-pair covariance). The 1D stack adds the proton cross-checks:
// antiprotons, and protons in the DCA_xy core and tail (low pT).
// (Lambda, Xi and Omega were removed on 6 Dec 2026, to be added back later.)
enum Species : int {
  kBulk = 0,
  kPion,
  kKaon,
  kProton,
  kAntiProton, // first species of the 1D-only part
  kProtonDcaCore,
  kProtonDcaTail,
  kNSpecies
};
constexpr int KNSp2D = kAntiProton; // = 4
constexpr int KNSp1D = kNSpecies;   // = 7

constexpr std::array<const char*, KNSp1D> KSpName = {"bulk", "pion", "kaon", "proton", "antiproton", "protonDcaCore", "protonDcaTail"};

// ---- pT grid (Rule.h of TrajV0V0) ----------------------------------------------
constexpr int KNPt = 8;
constexpr std::array<double, KNPt + 1> KPtEdges = {0.2, 0.4, 0.8, 1.2, 1.8, 2.4, 3.0, 5.0, 10.0};
inline int ptBin(double pt)
{
  if (pt < KPtEdges[0] || pt >= KPtEdges[KNPt]) {
    return -1;
  }
  for (int i = 0; i < KNPt; ++i) {
    if (pt < KPtEdges[i + 1]) {
      return i;
    }
  }
  return -1;
}

constexpr int KDim2D = KNSp2D * KNPt; // 32
constexpr int KDim1D = KNSp1D * KNPt; // 56
constexpr int idx(int a, int i) { return a * KNPt + i; }

// ---- subevents, classes, bootstrap ----------------------------------------------
constexpr int KNGap = 2;
constexpr std::array<double, KNGap> KEtaGap = {0.0, 0.4}; // full gaps; A = [-0.8, -gap/2], B = [gap/2, 0.8]; 0.4 as in the PRL and the published ALICE v0(pT)
constexpr double KPoiEtaMax = 0.8;
constexpr double KRefPtLo = 0.2;
constexpr double KRefPtHi = 3.0;
constexpr int KMinNspec = 2; // a species (or reference half) is present with >= 2 particles

constexpr int KNRep = 50;
constexpr int KNSlot = KNRep + 1; // slot 0 = nominal
constexpr int KNCls = 3;
constexpr std::array<double, KNCls + 1> KClsEdges = {0., 20., 40., 80.};
constexpr int KNBin1 = 80; // 1% centrality bins of the per-bin subtraction, 0-80%
inline int classOfBin(int bin1)
{
  for (int c = 0; c < KNCls; ++c) {
    if (bin1 < KClsEdges[c + 1]) {
      return c;
    }
  }
  return -1;
}

// flat indices (TH1D bin = index + 1)
inline int64_t bsNN(int b, int c, int i, int j) { return ((static_cast<int64_t>(b) * KNCls + c) * KDim2D + i) * KDim2D + j; }
inline int64_t bs1(int b, int c, int i) { return (static_cast<int64_t>(b) * KNCls + c) * KDim1D + i; }
inline int64_t bsSp(int b, int c, int a) { return (static_cast<int64_t>(b) * KNCls + c) * KNSp1D + a; }
inline int64_t bsPr(int b, int c, int a, int d) { return ((static_cast<int64_t>(b) * KNCls + c) * KNSp2D + a) * KNSp2D + d; }
inline int64_t bsSc(int b, int c) { return static_cast<int64_t>(b) * KNCls + c; }
inline int64_t bsZ1(int b, int z, int i) { return (static_cast<int64_t>(b) * KNBin1 + z) * KDim1D + i; }
inline int64_t bsZSp(int b, int z, int a) { return (static_cast<int64_t>(b) * KNBin1 + z) * KNSp1D + a; }
inline int64_t bsZPr(int b, int z, int a, int d) { return ((static_cast<int64_t>(b) * KNBin1 + z) * KNSp2D + a) * KNSp2D + d; }

constexpr int64_t KLenNN = static_cast<int64_t>(KNSlot) * KNCls * KDim2D * KDim2D;
constexpr int64_t KLen1 = static_cast<int64_t>(KNSlot) * KNCls * KDim1D;
constexpr int64_t KLenSp = static_cast<int64_t>(KNSlot) * KNCls * KNSp1D;
constexpr int64_t KLenPr = static_cast<int64_t>(KNSlot) * KNCls * KNSp2D * KNSp2D;
constexpr int64_t KLenSc = static_cast<int64_t>(KNSlot) * KNCls;
constexpr int64_t KLenZ1 = static_cast<int64_t>(KNSlot) * KNBin1 * KDim1D;
constexpr int64_t KLenZSp = static_cast<int64_t>(KNSlot) * KNBin1 * KNSp1D;
constexpr int64_t KLenZPr = static_cast<int64_t>(KNSlot) * KNBin1 * KNSp2D * KNSp2D;

/// layout fingerprint written next to the sums; the offline macros check it
inline std::string layoutString()
{
  std::string s = "rfsc-v4 sp2D=" + std::to_string(KNSp2D) + " sp1D=" + std::to_string(KNSp1D) + " npt=" + std::to_string(KNPt) +
                  " slots=" + std::to_string(KNSlot) + " cls=" + std::to_string(KNCls) + " bins=" + std::to_string(KNBin1) + " gaps=" + std::to_string(KNGap) + " gap1=" + std::to_string(KEtaGap[1]) + " sp:";
  for (const auto& n : KSpName) {
    s += std::string(" ") + n;
  }
  return s;
}

} // namespace o2::analysis::rfsc

#endif // PWGCF_EBYEFLUCTUATIONS_CORE_RADIALFLOWSPECIESCOVLAYOUT_H_
