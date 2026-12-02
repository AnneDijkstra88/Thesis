 #include "Framework/runDataProcessing.h"
#include "Framework/AnalysisTask.h"
#include "Framework/AnalysisDataModel.h"
#include "Common/DataModel/TrackSelectionTables.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include <cmath>
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/FT0Corrected.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/Multiplicity.h"
#include <vector>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <CCDB/BasicCCDBManager.h>
#include <fstream>
#include <stdexcept>
#include <string>
#include <TFile.h>
#include <memory>


using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace constants::math;

struct MyPIDTask
{
    Configurable<std::string> cfgReferenceRootFile{"cfgReferenceRootFile", "MeanPtResults.root", "ROOT file containing reference mean pT"};
    Configurable<int> cfgCentralityChoice{"cfgCentralityChoice", 1, "Centrality estimator: 1=FT0C, 2=FT0M, 3=FDDM, 4=FV0A"};

    static constexpr int KNEta = 9;
    static constexpr int KNCent = 8;
    static constexpr int KNPt = 8;

    inline static constexpr double ptEdges[KNPt + 1] = {0.0, 0.2, 0.3, 0.5, 0.7, 1.0, 2.0, 5.0, 10.0};
    // reference for <[pt]>
    std::unique_ptr<TProfile2D> referenceProfile;
    // reference for <n(pt)>
    std::unique_ptr<TProfile3D> referenceNPtProfile;
    
    std::unique_ptr<TProfile2D> referenceMeanPtASpecies;
    std::unique_ptr<TProfile2D> referenceMeanPtCSpecies;
    
    std::unique_ptr<TProfile3D> referenceMeanPtSpecies;
    std::unique_ptr<TProfile3D> referenceNPtASpecies;
    std::unique_ptr<TProfile3D> referenceNPtCSpecies;
    enum PIDIdx {
        kInclusiveIdx = 0,
        kPiMinusIdx,
        kPiPlusIdx,
        kPiAllIdx,
        kKaMinusIdx,
        kKaPlusIdx,
        kKaAllIdx,
        kAntiPrIdx,
        kPrIdx,
        kPrAllIdx,
        KNsp
    };
    enum ECentralityEstimator {
        kCentFT0C = 1,
        kCentFT0M = 2,
        kCentFDDM = 3,
        kCentFV0A = 4
    };
    
    template <typename TCollision>
    float getCentrality(const TCollision& col) const
    {
        if (cfgCentralityChoice.value == kCentFT0C)
            return col.centFT0C();

        if (cfgCentralityChoice.value == kCentFT0M)
            return col.centFT0M();

        if (cfgCentralityChoice.value == kCentFDDM)
            return col.centFDDM();

        if (cfgCentralityChoice.value == kCentFV0A)
            return col.centFV0A();

        return -1.f;
    }
    int getPtBin(double pt) const
    {
        for (int ipt = 0; ipt < KNPt; ++ipt) {
            if (pt >= ptEdges[ipt] &&
                pt < ptEdges[ipt + 1]) {

                return ipt;
            }
        }
        return -1;
    }

    inline static const std::vector<float> etaLw = {-0.8, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6};
    inline static const std::vector<float> etaUp = {0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8};
    static constexpr int numEtaRanges = 3;
    inline static constexpr float etaLwA[numEtaRanges] = {-0.8, -0.8, -0.8};
    inline static constexpr float etaUpA[numEtaRanges] = {-0.05, -0.1, -0.2};
    inline static constexpr float etaLwB[numEtaRanges] = {0.05, 0.1, 0.2};
    inline static constexpr float etaUpB[numEtaRanges] = {0.8, 0.8, 0.8};
    static constexpr int numSpeciesComb = 10;
    std::shared_ptr<TProfile3D> Tnum[numEtaRanges][2];
    std::shared_ptr<TProfile2D> TmeanPt[numEtaRanges][2];
    std::shared_ptr<TProfile3D> TmeanNPt[numEtaRanges][2];
    std::unique_ptr<TProfile2D> refMeanPt[numEtaRanges][2];
    std::unique_ptr<TProfile3D> refMeanNPt[numEtaRanges][2];
    std::shared_ptr<TProfile3D> TnumSigma[numEtaRanges][2][numSpeciesComb];
    std::shared_ptr<TProfile2D> TmeanNPtComb[numEtaRanges][2][numSpeciesComb][2];
    std::unique_ptr<TProfile2D> refMeanNPtComb[numEtaRanges][2][numSpeciesComb][2];
    // Species in subevent a
    inline static constexpr int speciesA[numSpeciesComb] = {
        kPiAllIdx,
        kPiAllIdx,
        kPiAllIdx,
        kPiAllIdx,
        kKaAllIdx,
        kKaAllIdx,
        kKaAllIdx,
        kPrAllIdx,
        kPrAllIdx,
        kInclusiveIdx
    };
    // Species in subevent b
    inline static constexpr int speciesB[numSpeciesComb] = {
        kPiAllIdx,
        kKaAllIdx,
        kPrAllIdx,
        kInclusiveIdx,
        kKaAllIdx,
        kPrAllIdx,
        kInclusiveIdx,
        kPrAllIdx,
        kInclusiveIdx,
        kInclusiveIdx
    };

    // Names for the particle combinations
    inline static constexpr const char* speciesCombNames[numSpeciesComb] = {
        "PiPi", "PiKa", "PiPr", "PiH",
        "KaKa", "KaPr", "KaH",
        "PrPr", "PrH", "HH"
    };

    //using MyCollisions = soa::Join<aod::Collisions, aod::CentFT0Cs, aod::PVMults, aod::MultsGlobal>;
    //using MyTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTPCFullPr, aod::pidTPCFullKa, aod::pidTOFbeta, aod::pidTOFFullKa, aod::pidTOFFullPr, aod::TrackSelection, aod::pidTOFFullPi>;
    using GeneralCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::FT0sCorrected, aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFDDMs, aod::CentFV0As, aod::CentNTPVs>;
    Filter collisionFilter = nabs(aod::collision::posZ) < 10.f;
    using AodCollisionsSel = soa::Filtered<GeneralCollisions>;
    using UnfilteredTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullPr, aod::pidTPCFullKa, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullPr, aod::pidTOFFullKa>;
    Filter trackFilter = aod::track::pt > 0.2f&&
                         aod::track::pt < 10.0f&&
                         requireGlobalTrackInFilter();
    using AodTracksSel = soa::Filtered<UnfilteredTracks>;
    template <typename TTrack>
    int getNsigmaPID(const TTrack& track)
    {
        // TPC PID selection
        bool isPion = std::abs(track.tpcNSigmaPi()) < 3.0f;
        bool isKaon = std::abs(track.tpcNSigmaKa()) < 3.0f;
        bool isProton = std::abs(track.tpcNSigmaPr()) < 3.0f;

        // TOF threshold
        float ptCutTOF = 0.3f;

        if (track.pt() > ptCutTOF) {

            // Above threshold, require a TOF match
            if (!track.hasTOF()) {
                return 0;
            }
            // Require both TPC and TOF PID
            isPion = isPion && std::abs(track.tofNSigmaPi()) < 3.0f;
            isKaon = isKaon && std::abs(track.tofNSigmaKa()) < 3.0f;
            isProton = isProton && std::abs(track.tofNSigmaPr()) < 3.0f;
        }

        // Reject ambiguous tracks
        if ((isPion && isKaon) || (isPion && isProton) || (isKaon && isProton)) {
            return 0;
        }
        // Return particle ID
        if (isPion) {
            return 1;
        } else if (isKaon) {
            return 2;
        } else if (isProton) {
            return 3;
        }
        return 0;
    }
  HistogramRegistry histos{"histos", {}};
  void init(InitContext const&)
  {
    //const AxisSpec centAxis{cfgAxisCent, "Centrality (%)"};
    const AxisSpec centAxis{std::vector<double>{0., 1., 5., 10., 20., 40., 60., 80., 100.}, "Centrality (%)"};
    const AxisSpec ptAxis{std::vector<double>{0.0, 0.2, 0.3, 0.5, 0.7,1.0, 2.0, 5.0, 10.0},"pT (GeV/c)" };
    // QA Histograms
    // BEFORE EVENT SELECTIONS
    histos.add("BeforeEventSelection/vertexZ", "Vertex Z;z_{vtx} (cm);Number of collisions", kTH1F, {{200, -20., 20.}});
    histos.add("BeforeSelection/eta", "eta", kTH1F, {{100,-2.,2.}});
    histos.add("BeforeEventSelection/centrality", "Centrality;Centrality (%);Number of collisions", kTH1F, {{101, -0.5, 100.5}});
    histos.add("BeforeEventSelection/tracksize", "Track multiplicity;N_{tracks};Number of collisions", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeEventSelection/vertexZ_tracksize", "Vertex Z vs multiplicity;z_{vtx} (cm);N_{tracks}", kTH2F, {{200, -20., 20.}, {4000, 0., 4000.}});

    // BEFORE TRACK SELECTIONS AFTER EVENT SELECTION
    histos.add("BeforeSelection/vertexZ", "Vertex Z after event selection;z_{vtx} (cm);Number of collisions", kTH1F, {{200, -20., 20.}});
    histos.add("BeforeSelection/pt", "Transverse momentum;p_{T} (GeV/c);Number of tracks", kTH1F, {{200, 0., 20.}});
    histos.add("BeforeSelection/phi", "Azimuthal angle;#varphi (rad);Number of tracks", kTH1F, {{100, 0., 6.283185}});
    histos.add("BeforeSelection/centrality", "Centrality;Centrality (%);Number of collisions", kTH1F, {{101, -0.5, 100.5}});
    histos.add("BeforeSelection/tracksize", "tracksize;tracksize;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeSelection/multNtrackPV", "Ntrackpv;Ntrackpv;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeSelection/tracksize_PVtracks","PV tracks vs tracksize; NtrackPV;tracksize", kTH2F, {{4000, 0., 4000.}, {4000, 0., 4000.}});
    histos.add("BeforeSelection/tracksize_centrality", "N_{tracks} vs centrality;Centrality (%);N_{tracks}", kTH2F, {{101,-0.5,100.5}, {4000, 0., 4000.}});

    histos.add("BeforeSelection/tpcsignal", "tpcsignal", kTH1F, {{200,0.,10.}});
    histos.add("BeforeSelection/tpcSignalVsP", "TPC signal vs momentum;p (GeV/c);TPC dE/dx", kTH2F, {{200, 0., 10.}, {200, 0., 1000.}});
    histos.add("BeforeSelection/betaVsP","TOF #beta vs momentum;p (GeV/c);#beta", kTH2F, {{200, 0., 5.}, {200, 0., 1.2}});
    // tpc
    histos.add("BeforeSelection/nSigmaVsPitpc", "nsigmaPitpc;p (GeV/c);nsigmaPi", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("BeforeSelection/nSigmaVsPrtpc", "nsigmaPrtpc;p (GeV/c);nsigmaPr", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("BeforeSelection/nSigmaVsKatpc", "nsigmaKatpc;p (GeV/c);nsigmaKa", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    // tof
    histos.add("BeforeSelection/nSigmaVsKatof", "nsigmaKatof;p (GeV/c);nsigmaKa", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("BeforeSelection/nSigmaVsPitof", "nsigmaPitof;p (GeV/c);nsigmaPi", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("BeforeSelection/nSigmaVsPrtof", "nsigmaPrtof;p (GeV/c);nsigmaPr", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      
    histos.add("BeforeSelection/nSigmatofvstpcPi", "nSigmatofvstpcPi; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
    histos.add("BeforeSelection/nSigmatofvstpcKa", "nSigmatofvstpcKa; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
    histos.add("BeforeSelection/nSigmatofvstpcPr", "nSigmatofvstpcPr; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});

    // histogram of N tracks global on x axis, and Ntracks PV on y axis AFTER SELECTION 
    histos.add("AfterSelection/tracksize", "tracksize;tracksize;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("AfterSelection/multNtrackPV", "Ntrackpv;Ntrackpv;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize_PVtracks","PV tracks vs tracksize; NtrackPV;tracksize", kTH2F, {{4000, 0., 4000.}, {4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize_centrality", "N_{tracks} vs centrality;Centrality (%);N_{tracks}", kTH2F, {{101,-0.5,100.5}, {4000, 0., 4000.}});
    histos.add("AfterSelection/tpcsignal", "tpcsignal", kTH1F, {{200,0.,10.}});
    histos.add("AfterSelection/pt", "Transverse momentum;p_{T} (GeV/c);Number of tracks", kTH1F, {{200, 0., 20.}});
    histos.add("AfterSelection/phi", "Azimuthal angle;#varphi (rad);Number of tracks", kTH1F, {{100, 0., 6.283185}});
    histos.add("AfterSelection/eta", "eta", kTH1F, {{100,-2.,2.}});
    histos.add("tracktime", "tracktime", kTH1F, {{200, -50., 50.}});
    // after cuts
    histos.add("AfterSelection/tpcSignalVsP", "TPC signal vs momentum;p (GeV/c);TPC dE/dx", kTH2F, {{200, 0., 10.}, {200, 0., 1000.}});
    histos.add("AfterSelection/betaVsP","TOF #beta vs momentum;p (GeV/c);#beta", kTH2F, {{200, 0., 5.}, {200, 0., 1.2}});
    // tpc
    histos.add("AfterSelection/nSigmaVsPitpc", "nsigmaPitpc;p (GeV/c);nsigmaPi", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("AfterSelection/nSigmaVsPrtpc", "nsigmaPrtpc;p (GeV/c);nsigmaPr", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("AfterSelection/nSigmaVsKatpc", "nsigmaKatpc;p (GeV/c);nsigmaKa", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    // tof
    histos.add("AfterSelection/nSigmaVsKatof", "nsigmaKatof;p (GeV/c);nsigmaKa", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("AfterSelection/nSigmaVsPitof", "nsigmaPitof;p (GeV/c);nsigmaPi", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
    histos.add("AfterSelection/nSigmaVsPrtof", "nsigmaPrtof;p (GeV/c);nsigmaPr", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      
    histos.add("AfterSelection/nSigmatofvstpcPi", "nSigmatofvstpcPi; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
    histos.add("AfterSelection/nSigmatofvstpcKa", "nSigmatofvstpcKa; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
    histos.add("AfterSelection/nSigmatofvstpcPr", "nSigmatofvstpcPr; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});

    // histograms pt distribution of individual particles
    histos.add("ptInclusive", "Inclusive counts;p_{T} (GeV/c);counts", kTH1F, {ptAxis});
    histos.add("ptPion", "Pion counts;p_{T} (GeV/c);counts", kTH1F, {ptAxis});
    histos.add("ptKaon", "Kaon counts;p_{T} (GeV/c);counts", kTH1F, {ptAxis});
    histos.add("ptProton", "Proton counts;p_{T} (GeV/c);counts", kTH1F, {ptAxis});
    // PION
    histos.add("ptPi", "Pions;p_{T} (GeV/c); entries", kTH1F, {{100, 0., 10.}});
    histos.add("etaPi", "Pions;#eta;Counts", kTH1F, {{100, -1., 1.}});
    histos.add("phiPi", "Pions;#varphi (rad);entries", kTH1F, {{100, 0., 6.2832}});
    // KAON
    histos.add("ptKa", "Kaons;p_{T} (GeV/c);entries", kTH1F, {{100, 0., 10.}});
    histos.add("etaKa", "Kaons;#eta;Counts", kTH1F, {{100, -1., 1.}});
    histos.add("phiKa", "Kaons;#varphi (rad);entries", kTH1F, {{100, 0., 6.2832}});
    // PROTON
    histos.add("ptPr", "Protons;p_{T} (GeV/c);entries", kTH1F, {{100, 0., 10.}});
    histos.add("etaPr", "Protons;#eta;entries", kTH1F, {{100, -1., 1.}});
    histos.add("phiPr", "Protons;#varphi (rad);entries", kTH1F, {{100, 0., 6.2832}});
    // centrality for particles
    histos.add("centPi", "Pions;Centrality (%);entries", kTH1F, {{90, 0., 90.}});
    histos.add("centKa", "Kaons;Centrality (%);entries", kTH1F, {{90, 0., 90.}});
    histos.add("centPr", "Protons;Centrality (%);entries", kTH1F, {{90, 0., 90.}});
    histos.add("NtracksPV_MeanpT", "Mean p_{T} vs NtracksPV;N_{tracks,PV};[p_{T}] (GeV/c)", kTH2F, {{400, 0., 4000.}, {100, 0., 2.}});
    // for mean pt and n(pt) values to store <[pt]> 
    histos.add("Prof_MeanpT_Cent_Eta", "<[pT]> in centrality and in eta bins;Centrality (%);Eta bin;Mean pT (GeV/c)", kTProfile2D, {{101,-0.5,100.5}, {KNEta, -0.5, KNEta - 0.5}});
    histos.add("Prof_MeanpT_Cent_EtaA", "Mean pT subevent A;Centrality (%);<[pT]_{A}>", kTProfile, {{101, -0.5, 100.5}});
    histos.add("Prof_MeanpT_Cent_EtaC", "Mean pT subevent C;Centrality (%);<[pT]_{C}>", kTProfile, {{101, -0.5, 100.5}});
    histos.add("Prof_MeanpT_Cent_Eta_Species", "Mean pT;Centrality (%);Eta bin;Particle species", kTProfile3D,{{101, -0.5, 100.5}, {KNEta, -0.5, KNEta - 0.5}, {KNsp, -0.5, KNsp - 0.5}});
    histos.add("Prof_MeanpT_Cent_EtaA_Species", "Mean pT subevent A;Centrality (%);Particle species", kTProfile2D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}});
    histos.add("Prof_MeanpT_Cent_EtaC_Species", "Mean pT subevent C;Centrality (%);Particle species", kTProfile2D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}});

    histos.add("Prof_nPt_Cent_Eta_Pt", "<n(pT)>;Centrality (%);Eta bin;pT (GeV/c)",kTProfile3D, {{101,-0.5,100.5}, {KNEta, -0.5, KNEta - 0.5}, ptAxis});
    histos.add("Prof_nPt_Cent_PtA", "<n_{A}(pT)>;Centrality (%);pT (GeV/c)", kTProfile2D, {{101, -0.5, 100.5}, ptAxis});
    histos.add("Prof_nPt_Cent_PtC", "<n_{C}(pT)>;Centrality (%);pT (GeV/c)", kTProfile2D, {{101, -0.5, 100.5}, ptAxis});
    histos.add("Prof_nPt_Cent_PtA_species", "Mean nA(pT) per species;Centrality (%);Particle species;pT (GeV/c)", kTProfile3D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}, ptAxis});
    histos.add("Prof_nPt_Cent_PtC_species", "Mean nC(pT) per species;Centrality (%);Particle species;pT (GeV/c)", kTProfile3D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}, ptAxis});
    histos.add("Prof_NPt_Cent_Pt_Species", "Mean particle counts;Centrality (%);pT (GeV/c);Particle species", kTProfile3D, {{101, -0.5, 100.5}, ptAxis, {KNsp, -0.5, KNsp - 0.5}});

    // plot delta pt versus centrality
    histos.add("hdelta_ptVScent", "delta pt vs centrality ;centrality (%); delta_pT (GeV/c)", kTH2F, {{101,-0.5,100.5}, {200, -1.0, 1.0}});

    // C2 for kinclusive
    histos.add("Prof_c2_Cent_Eta", "c2 in centrality and in eta bins;Centrality (%);Eta bin;c2 ", kTProfile2D, {{101,-0.5,100.5}, {KNEta, -0.5, KNEta - 0.5}});
    // C2 for all species
    histos.add("Prof_c2_Cent_Eta_Species", "c2 for different species;Centrality (%);Eta bin;Particle species", kTProfile3D,{{101, -0.5, 100.5}, {KNEta, -0.5, KNEta - 0.5}, {KNsp, -0.5, KNsp - 0.5}});
      
    // c2sub for kinclusive 
    histos.add("c2subVScent", "c2sub vs centrality ;centrality (%); c2sub", kTH2F, {{101,-0.5,100.5}, {200, -1.0, 1.0}});
    //c2sub for all species
    histos.add("Prof_v0Denominator_Species", "C2sub per species;Centrality (%);Particle species", kTProfile2D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}});
    
    histos.add("deltaNPtVsDeltaPt", "#delta n(p_{T}) vs #delta[p_{T}];#delta[p_{T}] (GeV/c);#delta n(p_{T})", kTH2F, {{200, -0.5, 0.5}, {500, -5.0, 5.0}});
    histos.add("deltaNPtVsDeltaPt2", "#delta n(p_{T}) vs #delta[p_{T}];#delta[p_{T}] (GeV/c);#delta n(p_{T})", kTH2F, {{200, -0.5, 0.5}, {500, -5.0, 5.0}});
    histos.add("deltaNPtVsDeltaPt3", "#delta n(p_{T}) vs #delta[p_{T}];#delta[p_{T}] (GeV/c);#delta n(p_{T})", kTH2F, {{200, -0.5, 0.5}, {500, -5.0, 5.0}});
      
    histos.add("deltaNPtA_vs_deltaPtC", "#delta n_{A}(p_{T}) vs #delta[p_{T}]_{C}; #delta[p_{T}]_{C} (GeV/c);#delta n_{A}(p_{T})", kTH2F,{{100, -0.2, 0.2}, {100, -0.2, 0.2}});
    histos.add("deltaNPtC_vs_deltaPtA", "#delta n_{C}(p_{T}) vs #delta[p_{T}]_{A}; #delta[p_{T}]_{A} (GeV/c);#delta n_{C}(p_{T})", kTH2F,{{100, -0.2, 0.2}, {100, -0.2, 0.2}});
      
    // for v0 calculation
    // Numerator: <delta nA(pT) delta[pT]C>
    histos.add("Prof_v0Denominator","C2sub;Centrality (%);C2sub (GeV/c)^{2}",kTProfile, {{101, -0.5, 100.5}});
    // for all species
    histos.add("Prof_v0Numerator_Species", "v0 numerator per species;Centrality (%);Particle species;pT (GeV/c)", kTProfile3D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}, ptAxis});
    histos.add("Prof_v0MeanNPt_Species", "Mean nA(pT) per species;Centrality (%);Particle species;pT (GeV/c)", kTProfile3D, {{101, -0.5, 100.5}, {KNsp, -0.5, KNsp - 0.5}, ptAxis});
    for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
        for (int idir = 0; idir < 2; ++idir) {
            std::string name = "Tnum/Gap"
                          + std::to_string(ieta)
                          + "/" + (idir == 0 ? "ab" : "ba");

            Tnum[ieta][idir] = histos.add<TProfile3D>(
                name.c_str(),
                "v0 numerator;Centrality (%);Particle species;pT (GeV/c)",
                kTProfile3D,
                {{101, -0.5, 100.5},
                {KNsp, -0.5, static_cast<double>(KNsp) - 0.5},
                ptAxis});
         }
    }
    for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
        for (int isub = 0; isub < 2; ++isub) {
            std::string suffix = "/Gap"
                            + std::to_string(ieta)
                            + "/" + (isub == 0 ? "a" : "b");

            TmeanPt[ieta][isub] = histos.add<TProfile2D>(
                ("TmeanPt" + suffix).c_str(),
                "Mean pT;Centrality (%);Particle species",
                kTProfile2D,
                {{101, -0.5, 100.5},
                {KNsp, -0.5, static_cast<double>(KNsp) - 0.5}});

            TmeanNPt[ieta][isub] = histos.add<TProfile3D>(
                ("TmeanNPt" + suffix).c_str(),
                "Mean n(pT);Centrality (%);Particle species;pT (GeV/c)",
                kTProfile3D,
                {{101, -0.5, 100.5},
                {KNsp, -0.5, static_cast<double>(KNsp) - 0.5},
                ptAxis});
        }
    }
    for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
        for (int idir = 0; idir < 2; ++idir) {
            for (int icomb = 0; icomb < numSpeciesComb; ++icomb) {
                std::string suffix = "/Gap"
                    + std::to_string(ieta)
                    + "/" + (idir == 0 ? "ab" : "ba")
                    + "/" + speciesCombNames[icomb];

                // Spectral covariance
                TnumSigma[ieta][idir][icomb] =
                    histos.add<TProfile3D>(
                        ("TnumSigma" + suffix).c_str(),
                        "Spectral covariance;Centrality (%);p_{T,a} (GeV/c);p_{T,b} (GeV/c)",
                        kTProfile3D,
                        {{101, -0.5, 100.5},
                        ptAxis,
                        ptAxis});

                // Reference spectra for a and b
                for (int isub = 0; isub < 2; ++isub) {

                    std::string refName = "TmeanNPtComb"
                        + suffix
                        + "/" + (isub == 0 ? "a" : "b");

                    TmeanNPtComb[ieta][idir][icomb][isub] =
                        histos.add<TProfile2D>(
                            refName.c_str(),
                            "Mean n(pT);Centrality (%);p_{T} (GeV/c)",
                            kTProfile2D,
                            {{101, -0.5, 100.5}, ptAxis});
                }
            }
        }
    }

      
    if (doprocessFluc) {

          // Open the ROOT file from the mean pT calculation
          std::unique_ptr<TFile> referenceFile(
              TFile::Open(cfgReferenceRootFile.value.c_str(), "READ")
          );

          if (!referenceFile || referenceFile->IsZombie()) {
              throw std::runtime_error(
                  "Cannot open MeanPtResults.root"
              );
          }
          auto* meanSpecies = referenceFile->Get<TProfile3D>(
              "my-p-i-d-task/Prof_MeanpT_Cent_Eta_Species"
          );

          if (!meanSpecies) {
              throw std::runtime_error(
                  "Cannot find Prof_MeanpT_Cent_Eta_Species"
              );
          }

          // Check histogram dimensions
          if (meanSpecies->GetNbinsX() != 101 ||
              meanSpecies->GetNbinsY() != KNEta ||
              meanSpecies->GetNbinsZ() != KNsp) {

              throw std::runtime_error(
                  "Incorrect species mean pT reference binning"
              );
          }

          // Clone the profile
          referenceMeanPtSpecies.reset(
              static_cast<TProfile3D*>(
                  meanSpecies->Clone("referenceMeanPtSpecies")
              )
          );

          // Detach it from the ROOT file
          referenceMeanPtSpecies->SetDirectory(nullptr);
          // Retrieve the previously calculated reference profile
          auto* meanProfile = referenceFile->Get<TProfile2D>(
              "my-p-i-d-task/Prof_MeanpT_Cent_Eta"
          );

          if (!meanProfile) {
              throw std::runtime_error(
                  "Cannot find Prof_MeanpT_Cent_Eta"
              );
          }

          // Check that the dimensions are correct
          if (meanProfile->GetNbinsX() != 101 ||
              meanProfile->GetNbinsY() != KNEta) {
              throw std::runtime_error(
                  "Incorrect reference profile binning"
              );
          }

          // Make an independent copy of the histogram
          referenceProfile.reset(
              static_cast<TProfile2D*>(
                  meanProfile->Clone("referenceMeanPt")
              )
          );
          // Detach from the input ROOT file
          referenceProfile->SetDirectory(nullptr);
          
          auto* nPtProfile = referenceFile->Get<TProfile3D>(
                  "my-p-i-d-task/Prof_nPt_Cent_Eta_Pt"
              );

              if (!nPtProfile) {
                  throw std::runtime_error(
                      "Cannot find Prof_nPt_Cent_Eta_Pt"
                  );
              }

              // Check all three dimensions
              if (nPtProfile->GetNbinsX() != 101 ||
                  nPtProfile->GetNbinsY() != KNEta ||
                  nPtProfile->GetNbinsZ() != KNPt) {

                  throw std::runtime_error(
                      "Incorrect n(pT) reference binning"
                  );
              }

              referenceNPtProfile.reset(
                  static_cast<TProfile3D*>(
                      nPtProfile->Clone("referenceMeanNPt")
                  )
              );

              referenceNPtProfile->SetDirectory(nullptr);
          
          auto* meanPtASpecies = referenceFile->Get<TProfile2D>(
              "my-p-i-d-task/Prof_MeanpT_Cent_EtaA_Species"
          );

          auto* meanPtCSpecies = referenceFile->Get<TProfile2D>(
              "my-p-i-d-task/Prof_MeanpT_Cent_EtaC_Species"
          );

          if (!meanPtASpecies || !meanPtCSpecies) {
              throw std::runtime_error(
                  "Cannot find species mean pT references"
              );
          }

          referenceMeanPtASpecies.reset(
              static_cast<TProfile2D*>(
                  meanPtASpecies->Clone("referenceMeanPtASpecies")
              )
          );

          referenceMeanPtCSpecies.reset(
              static_cast<TProfile2D*>(
                  meanPtCSpecies->Clone("referenceMeanPtCSpecies")
              )
          );

          referenceMeanPtASpecies->SetDirectory(nullptr);
          referenceMeanPtCSpecies->SetDirectory(nullptr);
          auto* nPtASpecies = referenceFile->Get<TProfile3D>(
              "my-p-i-d-task/Prof_nPt_Cent_PtA_species"
          );

          auto* nPtCSpecies = referenceFile->Get<TProfile3D>(
              "my-p-i-d-task/Prof_nPt_Cent_PtC_species"
          );

          if (!nPtASpecies || !nPtCSpecies) {
              throw std::runtime_error(
                  "Missing species n(pT) reference profiles"
              );
          }

          if (nPtASpecies->GetNbinsX() != 101 ||
              nPtASpecies->GetNbinsY() != KNsp ||
              nPtASpecies->GetNbinsZ() != KNPt ||
              nPtCSpecies->GetNbinsX() != 101 ||
              nPtCSpecies->GetNbinsY() != KNsp ||
              nPtCSpecies->GetNbinsZ() != KNPt) {
              throw std::runtime_error(
                  "Incorrect species n(pT) reference binning"
              );
          }

          referenceNPtASpecies.reset(
              static_cast<TProfile3D*>(
                  nPtASpecies->Clone("referenceNPtASpecies")
              )
          );

          referenceNPtCSpecies.reset(
              static_cast<TProfile3D*>(
                  nPtCSpecies->Clone("referenceNPtCSpecies")
              )
          );

          referenceNPtASpecies->SetDirectory(nullptr);
          referenceNPtCSpecies->SetDirectory(nullptr);
          // Load reference profiles for the three eta configurations

        for (int ieta = 0; ieta < numEtaRanges; ++ieta) {

            for (int isub = 0; isub < 2; ++isub) {

                std::string suffix = "/Gap"
                           + std::to_string(ieta)
                           + "/" + (isub == 0 ? "a" : "b");

                auto* hMeanPt = referenceFile->Get<TProfile2D>(
                    ("my-p-i-d-task/TmeanPt" + suffix).c_str());

                auto* hMeanNPt = referenceFile->Get<TProfile3D>(
                    ("my-p-i-d-task/TmeanNPt" + suffix).c_str());

                if (!hMeanPt || !hMeanNPt) {
                    throw std::runtime_error(
                        "Missing reference profiles for " + suffix);
                }

                refMeanPt[ieta][isub].reset(
                    static_cast<TProfile2D*>(hMeanPt->Clone()));
                refMeanNPt[ieta][isub].reset(
                    static_cast<TProfile3D*>(hMeanNPt->Clone()));
                refMeanPt[ieta][isub]->SetDirectory(nullptr);
                refMeanNPt[ieta][isub]->SetDirectory(nullptr);
            }
        }
                // Load reference spectra for particle combinations

        for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
            for (int idir = 0; idir < 2; ++idir) {
                for (int icomb = 0; icomb < numSpeciesComb; ++icomb) {
                    for (int isub = 0; isub < 2; ++isub) {
                        std::string name =
                            "my-p-i-d-task/TmeanNPtComb/Gap"
                            + std::to_string(ieta)
                            + "/" + (idir == 0 ? "ab" : "ba")
                            + "/" + speciesCombNames[icomb]
                            + "/" + (isub == 0 ? "a" : "b");

                        auto* h = referenceFile->Get<TProfile2D>(
                            name.c_str());

                        if (!h) {
                            throw std::runtime_error(
                                "Missing reference profile: " + name);
                        }

                        refMeanNPtComb[ieta][idir][icomb][isub].reset(
                            static_cast<TProfile2D*>(h->Clone()));
                        refMeanNPtComb[ieta][idir][icomb][isub]->SetDirectory(nullptr);
                    }
                }
            }
        }
    }
  }
  void processBeforeSelection(GeneralCollisions::iterator const& coll, UnfilteredTracks const& tracks){
    //before event selection
    float cent = getCentrality(coll);
    histos.fill(HIST("BeforeEventSelection/vertexZ"), coll.posZ());
    histos.fill(HIST("BeforeEventSelection/centrality"), cent);
    histos.fill(HIST("BeforeEventSelection/tracksize"), tracks.size());
    histos.fill(HIST("BeforeEventSelection/vertexZ_tracksize"), coll.posZ(), tracks.size());

    if (std::abs(coll.posZ()) >= 10.f) {
        return;
    }
    // before trackselections after this event selection
    histos.fill(HIST("BeforeSelection/vertexZ"), coll.posZ());
    histos.fill(HIST("BeforeSelection/centrality"), cent);
    histos.fill(HIST("BeforeSelection/tracksize"), tracks.size());
    histos.fill(HIST("BeforeSelection/multNtrackPV"), coll.multNTracksPV());
    histos.fill(HIST("BeforeSelection/tracksize_PVtracks"), coll.multNTracksPV(), tracks.size());
    histos.fill(HIST("BeforeSelection/tracksize_centrality"), cent, tracks.size());
    for (const auto& track : tracks) {
        float p = track.p();
        float eta = track.eta();
        histos.fill(HIST("BeforeSelection/eta"), eta);
        histos.fill(HIST("BeforeSelection/pt"), track.pt());
        histos.fill(HIST("BeforeSelection/phi"), track.phi());
        if (track.hasTPC()) {
            histos.fill(HIST("BeforeSelection/tpcsignal"), track.tpcSignal());
            histos.fill(HIST("BeforeSelection/tpcSignalVsP"), p, track.tpcSignal());
            histos.fill(HIST("BeforeSelection/nSigmaVsPitpc"), p, track.tpcNSigmaPi());
            histos.fill(HIST("BeforeSelection/nSigmaVsKatpc"), p, track.tpcNSigmaKa());
            histos.fill(HIST("BeforeSelection/nSigmaVsPrtpc"), p, track.tpcNSigmaPr());
        }
        if (track.hasTOF()) {
            histos.fill(HIST("BeforeSelection/betaVsP"), p, track.beta());
            histos.fill(HIST("BeforeSelection/nSigmaVsPitof"), p, track.tofNSigmaPi());
            histos.fill(HIST("BeforeSelection/nSigmaVsKatof"), p, track.tofNSigmaKa());
            histos.fill(HIST("BeforeSelection/nSigmaVsPrtof"), p, track.tofNSigmaPr());
            if (track.hasTPC()) {
                histos.fill(HIST("BeforeSelection/nSigmatofvstpcPi"), track.tofNSigmaPi(), track.tpcNSigmaPi());
                histos.fill(HIST("BeforeSelection/nSigmatofvstpcKa"), track.tofNSigmaKa(), track.tpcNSigmaKa());
                histos.fill(HIST("BeforeSelection/nSigmatofvstpcPr"), track.tofNSigmaPr(), track.tpcNSigmaPr());
            }
        }
    }
}

PROCESS_SWITCH(MyPIDTask, processBeforeSelection, "Fill QA before track selection", true);

  void processMean(AodCollisionsSel::iterator const& coll, AodTracksSel const& tracks) {
    float cent = getCentrality(coll);
    double sumWi[KNsp][KNEta]{}, sumWipti[KNsp][KNEta]{};
    double sumWi2[KNsp][KNEta]{}, sumWi2pti2[KNsp][KNEta]{};
    double sumWi2pti1[KNsp][KNEta]{};
    // Counts in each pT bin for this collision
    double N[KNsp][KNEta][KNPt]{};
    // for subevent A and C new method 
    double nTracksA[numEtaRanges][KNsp]{};
    double nTracksB[numEtaRanges][KNsp]{};
    double sumPtA[numEtaRanges][KNsp]{};
    double sumPtB[numEtaRanges][KNsp]{};
    double NA[numEtaRanges][KNsp][KNPt]{};
    double NB[numEtaRanges][KNsp][KNPt]{};

    histos.fill(HIST("AfterSelection/tracksize"), tracks.size());
    histos.fill(HIST("AfterSelection/multNtrackPV"), coll.multNTracksPV());
    histos.fill(HIST("AfterSelection/tracksize_PVtracks"), coll.multNTracksPV(), tracks.size());
    histos.fill(HIST("AfterSelection/tracksize_centrality"), cent, tracks.size());
    for (const auto& track : tracks) {
        float p = track.p();
        double pt = track.pt();
        auto sign = track.sign();
        float eta = track.eta();
        float beta = track.beta();
        double w = 1.0;
        int id = getNsigmaPID(track);
        bool isPi = (id == 1);
        bool isKa = (id == 2);
        bool isPr = (id == 3);
        bool isSpecies[KNsp] = {
            true,
            isPi && sign < 0, isPi && sign > 0, isPi,
            isKa && sign < 0, isKa && sign > 0, isKa,
            isPr && sign < 0, isPr && sign > 0, isPr
        };
        int iptGap = getPtBin(track.pt());
        for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
            for (int isp = 0; isp < KNsp; ++isp) {
                if (!isSpecies[isp])
                continue;
        // Subevent a
                if (eta > etaLwA[ieta] && eta < etaUpA[ieta]) {
                    nTracksA[ieta][isp] += 1.0;
                    sumPtA[ieta][isp] += track.pt();
                    if (iptGap >= 0 && iptGap < KNPt) {
                        NA[ieta][isp][iptGap] += 1.0;
                    }
                }
        // Subevent b
                if (eta > etaLwB[ieta] && eta < etaUpB[ieta]) {
                    nTracksB[ieta][isp] += 1.0;
                    sumPtB[ieta][isp] += track.pt();
                    if (iptGap >= 0 && iptGap < KNPt) {
                    NB[ieta][isp][iptGap] += 1.0;
                    }
                }
            }
        }
        if (cent >= 10.0 && cent < 20.0) {
            histos.fill(HIST("ptInclusive"), pt);
            if (isPi)
                histos.fill(HIST("ptPion"), pt);
            if (isKa)
                histos.fill(HIST("ptKaon"), pt);
            if (isPr)
                histos.fill(HIST("ptProton"), pt);
        }        
        histos.fill(HIST("tracktime"), track.trackTime());
        histos.fill(HIST("AfterSelection/eta"), eta);
        histos.fill(HIST("AfterSelection/pt"), track.pt());
        histos.fill(HIST("AfterSelection/phi"), track.phi());
        histos.fill(HIST("AfterSelection/tpcsignal"), track.tpcSignal());
        histos.fill(HIST("AfterSelection/tpcSignalVsP"), p, track.tpcSignal());
        histos.fill(HIST("AfterSelection/nSigmaVsPitpc"), p, track.tpcNSigmaPi());
        histos.fill(HIST("AfterSelection/nSigmaVsPrtpc"), p, track.tpcNSigmaPr());
        histos.fill(HIST("AfterSelection/nSigmaVsKatpc"), p, track.tpcNSigmaKa());
        if (track.hasTOF()) {
            histos.fill(HIST("AfterSelection/betaVsP"), p, track.beta());
            histos.fill(HIST("AfterSelection/nSigmaVsKatof"), p, track.tofNSigmaKa());
            histos.fill(HIST("AfterSelection/nSigmaVsPitof"), p, track.tofNSigmaPi());
            histos.fill(HIST("AfterSelection/nSigmaVsPrtof"), p, track.tofNSigmaPr());
            histos.fill(HIST("AfterSelection/nSigmatofvstpcPi"), track.tofNSigmaPi(), track.tpcNSigmaPi());
            histos.fill(HIST("AfterSelection/nSigmatofvstpcKa"), track.tofNSigmaKa(), track.tpcNSigmaKa());
            histos.fill(HIST("AfterSelection/nSigmatofvstpcPr"), track.tofNSigmaPr(), track.tpcNSigmaPr());
        }
    // Fill histograms for identified particles
        int pid = getNsigmaPID(track);
        if (pid == 1) {
            histos.fill(HIST("ptPi"), track.pt());
            histos.fill(HIST("etaPi"), track.eta());
            histos.fill(HIST("phiPi"), track.phi());
            histos.fill(HIST("centPi"), cent);
        } else if (pid == 2) {
            histos.fill(HIST("ptKa"), track.pt());
            histos.fill(HIST("etaKa"), track.eta());
            histos.fill(HIST("phiKa"), track.phi());
            histos.fill(HIST("centKa"), cent);
        } else if (pid == 3) {
            histos.fill(HIST("ptPr"), track.pt());
            histos.fill(HIST("etaPr"), track.eta());
            histos.fill(HIST("phiPr"), track.phi());
            histos.fill(HIST("centPr"), cent);
        }
    // calculate event mean [pt], without Tnum 
        for (int isp = 0; isp < KNsp; ++isp) {
            if (!isSpecies[isp])
                continue;
            for (int ieta = 0; ieta < KNEta; ++ieta) {
                if (eta <= etaLw[ieta] || eta > etaUp[ieta])
                    continue;
            // for p11 (meanpt)
                double pt = track.pt();
                sumWi[isp][ieta] += w;
                sumWipti[isp][ieta] += w * pt;
            // for p22
                sumWi2[isp][ieta] += w * w;
                sumWi2pti2[isp][ieta] += (w * w) * (pt * pt);
            // for p12
                sumWi2pti1[isp][ieta] += (w * w) * pt;
            // count number of particles in pt bins
                int ipt = getPtBin(pt);
                if (ipt >= 0 && ipt < KNPt) {
                    N[isp][ieta][ipt] += 1.0;
                }
            }
        }
    }
      // mean pt per ensemble, that is what the Tprofile does
      for (int ieta = 0; ieta < KNEta; ++ieta) {
          double nTracks = sumWi[kInclusiveIdx][ieta];
          if (nTracks <= 0.0)
              continue;
          for (int ipt = 0; ipt < KNPt; ++ipt) {
              double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
              if (ieta == 0) {
                  for (int isp = 0; isp < KNsp; ++isp) {
                      double totalSpecies = sumWi[isp][ieta];
                      if (totalSpecies <= 0.0)
                          continue;
                      histos.fill(HIST("Prof_NPt_Cent_Pt_Species"), cent, ptCenter, isp, N[isp][ieta][ipt]);
                  }
              }
              double nPt = N[kInclusiveIdx][ieta][ipt] / nTracks;
              histos.fill(HIST("Prof_nPt_Cent_Eta_Pt"), cent, ieta, ptCenter, nPt);
          }
          // this is for all particles
          if (sumWi[kInclusiveIdx][ieta] >= 1.0){
              // Mean pT of this collision in this eta interval meanPt =  p11
              double meanPt = sumWipti[kInclusiveIdx][ieta] / sumWi[kInclusiveIdx][ieta];
              // ensemble mean pt <[pt]> stored in tprofile
              histos.fill(HIST("Prof_MeanpT_Cent_Eta"), cent, ieta, meanPt);
          }
          for (int isp = 0; isp < KNsp; ++isp) {
                  if (sumWi[isp][ieta] <= 0.0)
                      continue;
                  double meanPt = sumWipti[isp][ieta] / sumWi[isp][ieta];
                  histos.fill(HIST("Prof_MeanpT_Cent_Eta_Species"), cent, ieta, isp, meanPt);
              }
      }
      
      // calculate mean n(pt) values for the two different eta ranges
      for (int isp = 0; isp < KNsp; ++isp) {
          double nTracksA = 0.0;
          double nTracksC = 0.0;
          // loop over eta A, total number of particles in those eta ranges
          for (int ieta = 1; ieta <= 4; ++ieta) {
              nTracksA += sumWi[isp][ieta];
          }
          // loop over eta C
          for (int ieta = 5; ieta <= 8; ++ieta) {
              nTracksC += sumWi[isp][ieta];
          }
          // calculate in each pt bin the number of particle
          for (int ipt = 0; ipt < KNPt; ++ipt) {
                  double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                  double NA = 0.0;
                  double NC = 0.0;
                  // Number of particles in this pT bin, and eta range A
                  for (int ieta = 1; ieta <= 4; ++ieta) {
                      NA += N[isp][ieta][ipt];
                  }
                  // Number of particles in this pT bin
                  for (int ieta = 5; ieta <= 8; ++ieta) {
                      NC += N[isp][ieta][ipt];
                  }
              // save <n(pt)>A and <n(pt)>C
                  if (nTracksA > 0.0) {
                      double nPtA = NA / nTracksA;
                      histos.fill(HIST("Prof_nPt_Cent_PtA_species"), cent, isp, ptCenter, nPtA);
                      if (isp == kInclusiveIdx) {
                          histos.fill(HIST("Prof_nPt_Cent_PtA"), cent, ptCenter, nPtA);
                      }
                  }
                  if (nTracksC > 0.0) {
                      double nPtC = NC / nTracksC;
                      histos.fill(HIST("Prof_nPt_Cent_PtC_species"), cent, isp, ptCenter, nPtC);
                      if (isp == kInclusiveIdx) {
                          histos.fill(HIST("Prof_nPt_Cent_PtC"), cent, ptCenter, nPtC);
                      }
                  }
              }
      }
      
      //calculate mean(pt) values for the two different eta ranges
      for (int isp = 0; isp < KNsp; ++isp) {
          double nTracksA = 0.0;
          double nTracksC = 0.0;

          double sumPtA = 0.0;
          double sumPtC = 0.0;

          // Number of particles and sum of pT in eta range A
          for (int ieta = 1; ieta <= 4; ++ieta) {
              nTracksA += sumWi[isp][ieta];
              sumPtA += sumWipti[isp][ieta];
          }
          // Number of particles and sum of pT in eta range C
          for (int ieta = 5; ieta <= 8; ++ieta) {
              nTracksC += sumWi[isp][ieta];
              sumPtC += sumWipti[isp][ieta];
          }
          if (nTracksA > 0.0) {
              double meanPtA = sumPtA / nTracksA;
              histos.fill(HIST("Prof_MeanpT_Cent_EtaA_Species"), cent, isp, meanPtA);
              if (isp == kInclusiveIdx) {
                  histos.fill(HIST("Prof_MeanpT_Cent_EtaA"), cent, meanPtA);
              }
          }
          if (nTracksC > 0.0) {
              double meanPtC = sumPtC / nTracksC;
              histos.fill(HIST("Prof_MeanpT_Cent_EtaC_Species"), cent, isp, meanPtC);
              if (isp == kInclusiveIdx) {
                  histos.fill(HIST("Prof_MeanpT_Cent_EtaC"), cent, meanPtC);
              }
          }
      } 
    // calculate for with the Tnum arrays
    // loop over the eta ranges and species to store the mean pT and mean n(pT) values in the TProfile histograms
    // calculate reference quantity <[pt]>, <n(pt)> 
    for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
        for (int isp = 0; isp < KNsp; ++isp) {
            double totalA = nTracksA[ieta][isp];
            double totalB = nTracksB[ieta][isp];
            if (totalA <= 0.0 || totalB <= 0.0)
                continue;
            double meanPtA = sumPtA[ieta][isp] / totalA;
            double meanPtB = sumPtB[ieta][isp] / totalB;

            TmeanPt[ieta][0]->Fill(cent, isp, meanPtA);
            TmeanPt[ieta][1]->Fill(cent, isp, meanPtB);

            for (int ipt = 0; ipt < KNPt; ++ipt) {
                double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                double nPtA = NA[ieta][isp][ipt] / totalA;
                double nPtB = NB[ieta][isp][ipt] / totalB;

                TmeanNPt[ieta][0]->Fill(cent, isp, ptCenter, nPtA);
                TmeanNPt[ieta][1]->Fill(cent, isp, ptCenter, nPtB);
            }
        }
    }
        // Reference spectra for different species combinations
    if (cent >= 0.0f && cent < 100.0f) {
        for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
            for (int idir = 0; idir < 2; ++idir) {
                for (int icomb = 0; icomb < numSpeciesComb; ++icomb) {

                    // Select the species in a and b
                    int ispA = (idir == 0) ?
                        speciesA[icomb] : speciesB[icomb];

                    int ispB = (idir == 0) ?
                        speciesB[icomb] : speciesA[icomb];

                    double totalA = nTracksA[ieta][ispA];
                    double totalB = nTracksB[ieta][ispB];

                    if (totalA <= 0.0 || totalB <= 0.0)
                        continue;

                    for (int ipt = 0; ipt < KNPt; ++ipt) {
                        double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                        double nPtA = NA[ieta][ispA][ipt] / totalA;
                        double nPtB = NB[ieta][ispB][ipt] / totalB;
                        TmeanNPtComb[ieta][idir][icomb][0]->Fill(cent, ptCenter, nPtA);
                        TmeanNPtComb[ieta][idir][icomb][1]->Fill(cent, ptCenter, nPtB);
                    }
                }
            }
        }
    }
      histos.fill(HIST("NtracksPV_MeanpT"), coll.multNTracksPV(), sumWipti[kInclusiveIdx][0] / sumWi[kInclusiveIdx][0]);
  }
    PROCESS_SWITCH(MyPIDTask, processMean, "Calculate reference mean pT", true);
    
    void processFluc(AodCollisionsSel::iterator const& coll, AodTracksSel const& tracks){
        float cent = getCentrality(coll);
        double sumWi[KNsp][KNEta]{}, sumWipti[KNsp][KNEta]{};
        double sumWi2[KNsp][KNEta]{}, sumWi2pti2[KNsp][KNEta]{};
        double sumWi2pti1[KNsp][KNEta]{};
        double N[KNsp][KNEta][KNPt]{};
        double pbar11Eta[KNEta]{};
        double nTracksA[numEtaRanges][KNsp]{};
        double nTracksB[numEtaRanges][KNsp]{};
        double sumPtA[numEtaRanges][KNsp]{};
        double sumPtB[numEtaRanges][KNsp]{};
        double NA[numEtaRanges][KNsp][KNPt]{};
        double NB[numEtaRanges][KNsp][KNPt]{};
        for (const auto& track : tracks) {
            auto sign = track.sign();
            float eta = track.eta();
            double w = 1.0;
            int id = getNsigmaPID(track);
            bool isPi = (id == 1);
            bool isKa = (id == 2);
            bool isPr = (id == 3);
            bool isSpecies[KNsp] = {
                true,
                isPi && sign < 0, isPi && sign > 0, isPi,
                isKa && sign < 0, isKa && sign > 0, isKa,
                isPr && sign < 0, isPr && sign > 0, isPr
            };
            int iptGap = getPtBin(track.pt());

            for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
                for (int isp = 0; isp < KNsp; ++isp) {
                    if (!isSpecies[isp])
                        continue;
        // Subevent a
                    if (eta > etaLwA[ieta] && eta < etaUpA[ieta]) {
                        nTracksA[ieta][isp] += 1.0;
                        sumPtA[ieta][isp] += track.pt();
                        if (iptGap >= 0 && iptGap < KNPt) {
                            NA[ieta][isp][iptGap] += 1.0;
                        }
                    }
        // Subevent b
                    if (eta > etaLwB[ieta] && eta < etaUpB[ieta]) {
                        nTracksB[ieta][isp] += 1.0;
                        sumPtB[ieta][isp] += track.pt();
                        if (iptGap >= 0 && iptGap < KNPt) {
                            NB[ieta][isp][iptGap] += 1.0;
                        }
                    }
                }
            }
            // calculate the mean pt per event. p11 and
            for (int isp = 0; isp < KNsp; ++isp) {
                if (!isSpecies[isp])
                    continue;
                for (int ieta = 0; ieta < KNEta; ++ieta) {
                    if (eta <= etaLw[ieta] || eta > etaUp[ieta])
                        continue;
                    // for p11 (meanpt)
                    double pt = track.pt();
                    sumWi[isp][ieta] += w;
                    sumWipti[isp][ieta] += w * pt;
                    // for p22
                    sumWi2[isp][ieta] += w * w;
                    sumWi2pti2[isp][ieta] += (w * w) * (pt * pt);
                    // for p12
                    sumWi2pti1[isp][ieta] += (w * w) * pt;
                    // count number of particles in pt bins
                    int ipt = getPtBin(pt);
                    if (ipt >= 0 && ipt < KNPt) {
                        N[isp][ieta][ipt] += 1.0;
                    }
                }
            }
        }
        if (cent >= 0.0f && cent < 100.0f) {
            // for <delta_n(pt) delta_[pt]> 
            for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
                for (int isp = 0; isp < KNsp; ++isp) {
                    double totalA = nTracksA[ieta][isp];
                    double totalB = nTracksB[ieta][isp];
                    if (totalA <= 0.0 || totalB <= 0.0)
                        continue;
                    // Event-wise mean pT
                    double meanPtA = sumPtA[ieta][isp] / totalA;
                    double meanPtB = sumPtB[ieta][isp] / totalB;
                    // Find reference bins for mean pT
                    int binA = refMeanPt[ieta][0]->FindBin(cent, isp);
                    int binB = refMeanPt[ieta][1]->FindBin(cent, isp);
                    // Check reference entries
                    if (refMeanPt[ieta][0]->GetBinEntries(binA) <= 0 ||
                        refMeanPt[ieta][1]->GetBinEntries(binB) <= 0)
                        continue;
                    // Calculate delta[pT]
                    double deltaPtA = meanPtA - refMeanPt[ieta][0]->GetBinContent(binA);
                    double deltaPtB = meanPtB - refMeanPt[ieta][1]->GetBinContent(binB);
                    // Loop over pT bins
                    for (int ipt = 0; ipt < KNPt; ++ipt) {
                        double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                        // Event-wise n(pT)
                        double nPtA = NA[ieta][isp][ipt] / totalA;
                        double nPtB = NB[ieta][isp][ipt] / totalB;

                        // Find reference bins for n(pT)
                        int binNPtA = refMeanNPt[ieta][0]->FindBin(cent, isp, ptCenter);
                        int binNPtB = refMeanNPt[ieta][1]->FindBin(cent, isp, ptCenter);
                        // Check reference entries
                        if (refMeanNPt[ieta][0]->GetBinEntries(binNPtA) <= 0 ||
                            refMeanNPt[ieta][1]->GetBinEntries(binNPtB) <= 0)
                            continue;
                        // Calculate delta n(pT)
                        double deltaNPtA = nPtA - refMeanNPt[ieta][0]->GetBinContent(binNPtA);
                        double deltaNPtB = nPtB - refMeanNPt[ieta][1]->GetBinContent(binNPtB);
                        // ab
                        Tnum[ieta][0]->Fill(cent, isp, ptCenter, deltaNPtA * deltaPtB);
                        // ba
                        Tnum[ieta][1]->Fill(cent, isp, ptCenter, deltaNPtB * deltaPtA);
                    }
                }
            }
            // <delta_n(pt)a delta_n(pt)b> for different particle combinations
            for (int ieta = 0; ieta < numEtaRanges; ++ieta) {
                for (int idir = 0; idir < 2; ++idir) {
                    for (int icomb = 0; icomb < numSpeciesComb; ++icomb) {
                        // Select species in a and b
                        int ispA = (idir == 0) ?
                            speciesA[icomb] : speciesB[icomb];
                        int ispB = (idir == 0) ?
                            speciesB[icomb] : speciesA[icomb];
                        double totalA = nTracksA[ieta][ispA];
                        double totalB = nTracksB[ieta][ispB];
                        if (totalA <= 0.0 || totalB <= 0.0)
                            continue;

                        // Store fluctuations for all pT bins
                        double deltaNA[KNPt]{};
                        double deltaNB[KNPt]{};
                        bool validBins = true;
                        for (int ipt = 0; ipt < KNPt; ++ipt) {
                            double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                            // Event-wise n(pT)
                            double nPtA = NA[ieta][ispA][ipt] / totalA;
                            double nPtB = NB[ieta][ispB][ipt] / totalB;

                            // Find reference bins
                            int binA = refMeanNPtComb[ieta][idir][icomb][0]->FindBin(cent, ptCenter);   
                            int binB = refMeanNPtComb[ieta][idir][icomb][1]->FindBin(cent, ptCenter);
                            // Check reference entries
                            if (refMeanNPtComb[ieta][idir][icomb][0]
                                    ->GetBinEntries(binA) <= 0 ||
                                refMeanNPtComb[ieta][idir][icomb][1]
                                    ->GetBinEntries(binB) <= 0) {

                                validBins = false;
                                break;
                            }

                            // Calculate delta n(pT)
                            deltaNA[ipt] = nPtA - refMeanNPtComb[ieta][idir][icomb][0]->GetBinContent(binA);
                            deltaNB[ipt] = nPtB - refMeanNPtComb[ieta][idir][icomb][1]->GetBinContent(binB);
                        }
                        if (!validBins)
                            continue;

                        // Loop over all combinations of pT bins
                        for (int iptA = 0; iptA < KNPt; ++iptA) {
                            double ptCenterA = 0.5 * (ptEdges[iptA] + ptEdges[iptA + 1]);
                            for (int iptB = 0; iptB < KNPt; ++iptB) {
                                double ptCenterB = 0.5 * (ptEdges[iptB] + ptEdges[iptB + 1]);
                                TnumSigma[ieta][idir][icomb]->Fill(cent, ptCenterA, ptCenterB, deltaNA[iptA] * deltaNB[iptB]);}
                        }
                    }
                }
            }

            int centBin = referenceProfile->GetXaxis()->FindBin(cent);
            int centBinNPt = referenceNPtProfile->GetXaxis()->FindBin(cent);
            // Loop over eta intervals
            for (int ieta = 0; ieta < KNEta; ++ieta) {
                // Only calculate if this interval has tracks
                if (sumWi[kInclusiveIdx][ieta] < 2.0)
                    continue;
                int bin = referenceProfile->GetBin(centBin, ieta + 1);
                // Check that the reference bin contains entries
                if (referenceProfile->GetBinEntries(bin) <= 0)
                    continue;
                double meanReference = referenceProfile->GetBinContent(bin);
                // mean pT = p11
                double p11 = sumWipti[kInclusiveIdx][ieta] / sumWi[kInclusiveIdx][ieta];
                double p22 = sumWi2pti2[kInclusiveIdx][ieta] / sumWi2[kInclusiveIdx][ieta];
                double p12 = sumWi2pti1[kInclusiveIdx][ieta] / sumWi2[kInclusiveIdx][ieta];
                double tau1 = sumWi2[kInclusiveIdx][ieta] / (sumWi[kInclusiveIdx][ieta] * sumWi[kInclusiveIdx][ieta]);
                // Reference mean pt  [<pt>] for this centrality and eta interval
                // Calculate pbar11 (which is delta_pt)
                double pbar11 = p11 - meanReference;
                pbar11Eta[ieta] = pbar11;
                // for delta_n(pt)
                double totalN = sumWi[kInclusiveIdx][ieta];
                if (totalN <= 0.0)
                    continue;
                // Calculate delta n(pT) for this eta interval
                for (int ipt = 0; ipt < KNPt; ++ipt) {
                    double ptWidth = ptEdges[ipt + 1] - ptEdges[ipt];
                    double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                    double nPt = N[kInclusiveIdx][ieta][ipt] /totalN;
                    int binNPt = referenceNPtProfile->GetBin(centBinNPt, ieta + 1, ipt + 1);
                    if (referenceNPtProfile->GetBinEntries(binNPt) <= 0)
                        continue;
                    double meanNPtReference = referenceNPtProfile->GetBinContent(binNPt);
                    double delta_n_Pt = nPt - meanNPtReference;
                    if (cent >= 40.0f && cent < 60.0f && ieta == 0) {
                        if (ipt == 2) {
                            histos.fill(HIST("deltaNPtVsDeltaPt"), pbar11, delta_n_Pt);
                        }
                        if (ipt == 4){
                            histos.fill(HIST("deltaNPtVsDeltaPt2"), pbar11, delta_n_Pt);
                        }
                        if (ipt == 5){
                            histos.fill(HIST("deltaNPtVsDeltaPt3"), pbar11, delta_n_Pt);
                        }
                    }
                    
                }
                // plot delta pt versus centrality for 1 eta bin
                if (ieta==0){
                    histos.fill(HIST("hdelta_ptVScent"), cent, pbar11);
                }

                // calculate pbar22 and c2
                double pbar22 = p22 - (2.0f * p12 * meanReference) + (meanReference * meanReference);
                double c2nom = (pbar11 * pbar11) - (tau1 * pbar22);
                double c2denom = (1.0f - tau1);
                if (c2denom <= 0.0)
                    continue;
                double c2 = c2nom / c2denom;
                if (!std::isfinite(c2))
                    continue;
                histos.fill(HIST("Prof_c2_Cent_Eta"), cent, ieta, c2);
            }
            // c2 for particle species
            if (cent >= 0.0f && cent < 100.0f) {
                int centBinSpecies = referenceMeanPtSpecies->GetXaxis()->FindBin(cent);
                for (int ieta = 0; ieta < KNEta; ++ieta) {
                    for (int isp = 0; isp < KNsp; ++isp) {
                        // Need at least two particles of this species
                        if (sumWi[isp][ieta] < 2.0)
                            continue;
                        // Find reference for centrality, eta and species
                        int bin = referenceMeanPtSpecies->GetBin(centBinSpecies, ieta + 1, isp + 1);
                        if (referenceMeanPtSpecies->GetBinEntries(bin) <= 0)
                            continue;
                        double meanReference = referenceMeanPtSpecies->GetBinContent(bin);
                        double p11 = sumWipti[isp][ieta] / sumWi[isp][ieta];
                        double p22 = sumWi2pti2[isp][ieta] / sumWi2[isp][ieta];
                        double p12 = sumWi2pti1[isp][ieta] / sumWi2[isp][ieta];
                        double tau1 = sumWi2[isp][ieta] / (sumWi[isp][ieta] * sumWi[isp][ieta]);
                        double pbar11 = p11 - meanReference;
                        double pbar22 = p22 - 2.0 * p12 * meanReference + meanReference * meanReference;
                        // Two-particle correlator
                        double numerator = pbar11 * pbar11 - tau1 * pbar22;
                        double denominator = 1.0 - tau1;
                        if (denominator <= 0.0)
                            continue;
                        double c2 = numerator / denominator;
                        if (!std::isfinite(c2))
                            continue;
                        histos.fill(HIST("Prof_c2_Cent_Eta_Species"), cent, ieta, isp, c2);
                    }
                }
            }
            // Calculate C2sub for the different particle species
            for (int isp = 0; isp < KNsp; ++isp) {
                double nTracksA = 0.0;
                double nTracksC = 0.0;
                double sumPtA = 0.0;
                double sumPtC = 0.0;

                // Eta range A (-0.8 to 0)
                for (int ieta = 1; ieta <= 4; ++ieta) {
                    nTracksA += sumWi[isp][ieta];
                    sumPtA += sumWipti[isp][ieta];
                }
                // Eta range C (0 to 0.8)
                for (int ieta = 5; ieta <= 8; ++ieta) {
                    nTracksC += sumWi[isp][ieta];
                    sumPtC += sumWipti[isp][ieta];
                }
                if (nTracksA > 0.0 && nTracksC > 0.0) {
                    // Event-wise mean pT
                    double meanPtA = sumPtA / nTracksA;
                    double meanPtC = sumPtC / nTracksC;

                    // Find centrality bins of the reference profiles
                    int centBinA = referenceMeanPtASpecies->GetXaxis()->FindBin(cent);
                    int centBinC = referenceMeanPtCSpecies->GetXaxis()->FindBin(cent);
                    // Find the species bins
                    int binA = referenceMeanPtASpecies->GetBin(centBinA, isp + 1);
                    int binC = referenceMeanPtCSpecies->GetBin(centBinC, isp + 1);

                    // Check that both reference bins contain entries
                    if (referenceMeanPtASpecies->GetBinEntries(binA) <= 0 ||
                        referenceMeanPtCSpecies->GetBinEntries(binC) <= 0) {
                        continue;
                    }

                    // Mean pT references for this species
                    double meanReferenceA = referenceMeanPtASpecies->GetBinContent(binA);
                    double meanReferenceC = referenceMeanPtCSpecies->GetBinContent(binC);
                    // Mean pT fluctuations
                    double deltaPtA = meanPtA - meanReferenceA;
                    double deltaPtC = meanPtC - meanReferenceC;

                    // C2sub for all particle species
                    histos.fill(HIST("Prof_v0Denominator_Species"),cent, isp, deltaPtA * deltaPtC);
                    if (isp == kInclusiveIdx) {
                        histos.fill(HIST("Prof_v0Denominator"),cent, deltaPtA * deltaPtC);
                    }
                    int centBinNPtA = referenceNPtASpecies->GetXaxis()->FindBin(cent);
                    int centBinNPtC = referenceNPtCSpecies->GetXaxis()->FindBin(cent);
                    for (int ipt = 0; ipt < KNPt; ++ipt) {
                        double ptCenter = 0.5 * (ptEdges[ipt] + ptEdges[ipt + 1]);
                        double NA = 0.0;
                        double NC = 0.0;
                        // Tracks in the current pT bin in eta range A
                        for (int ieta = 1; ieta <= 4; ++ieta) {
                            NA += N[isp][ieta][ipt];
                        }
                        // Tracks in the current pT bin in eta range C
                        for (int ieta = 5; ieta <= 8; ++ieta) {
                            NC += N[isp][ieta][ipt];
                        }
                        // Event-wise normalized n(pt)
                        double nPtA = NA / nTracksA;
                        double nPtC = NC / nTracksC;

                        // Reference bins: centrality, species, pT
                        int binNPtA = referenceNPtASpecies->GetBin(centBinNPtA, isp + 1, ipt + 1);
                        int binNPtC = referenceNPtCSpecies->GetBin(centBinNPtC, isp + 1, ipt + 1);
                        // Check that both reference bins have entries
                        if (referenceNPtASpecies->GetBinEntries(binNPtA) <= 0 ||
                            referenceNPtCSpecies->GetBinEntries(binNPtC) <= 0) {
                            continue;
                        }
                        // Ensemble mean n(pT) references
                        double meannPtA = referenceNPtASpecies->GetBinContent(binNPtA);
                        double meannPtC = referenceNPtCSpecies->GetBinContent(binNPtC);
                        // Event-wise n(pT) fluctuations
                        double deltaNPtA = nPtA - meannPtA;
                        double deltaNPtC = nPtC - meannPtC;
                        // Numerator for each species
                        histos.fill(HIST("Prof_v0Numerator_Species"), cent, isp, ptCenter, deltaNPtA * deltaPtC);
                        histos.fill(HIST("Prof_v0MeanNPt_Species"), cent, isp, ptCenter, nPtA);

                        if (cent >= 10.0f && cent < 20.0f && ipt == 4) {
                            histos.fill(HIST("deltaNPtA_vs_deltaPtC"),deltaPtC, deltaNPtA);
                            histos.fill(HIST("deltaNPtC_vs_deltaPtA"),deltaPtA, deltaNPtC);
                        }
                        
                    }
                }
            }

            // now we calculate c2sub in two different eta ranges
            for (int ietaA = 1; ietaA <= 4; ++ietaA) {
                int ietaC = KNEta - ietaA;
                double c2sub = pbar11Eta[ietaA] * pbar11Eta[ietaC];
                histos.fill(HIST("c2subVScent"), cent, c2sub);
            }
        }
    }
    PROCESS_SWITCH(MyPIDTask, processFluc, "Calculate pT fluctuations", true);
 
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<MyPIDTask>(cfgc)};
}
