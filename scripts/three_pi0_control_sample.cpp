#include <TH1F.h>
#include <TH2F.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TChain.h>
#include <TROOT.h>
#include <TString.h>
#include <TMath.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TLatex.h>
#include <TF1.h>
#include <TPad.h>
#include <glob.h> // Potrzebne do przeszukiwania folderów na Linuxie
#include <TROOT.h>
#include <TSystem.h>

#include <string>
#include <limits>
#include <unordered_map>
#include <vector>

#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include <TVector3.h>
#include <TRatioPlot.h>

#include "const.h"
#include "ErrorLogs.h"
#include "interference.h"
#include "inc/KLOETools.h"

#include <BRCorrectionFactors.h>
#include <double_gaus.h>

enum class HistogramType
{
  NEUTRAL_SIX_GAMMA_INV_MASS,
  ENERGY_SIX_GAMMA,
  NEUTRAL_FOUR_GAMMA_INV_MASS,
  ENERGY_FOUR_GAMMA,
  CHARGED_INV_MASS,
  CHI2_SIGNAL_KIN_FIT,
  DELTA_T_FIT,
  DELTA_T_TRILATERATION,
  TIME_CHARGED_TRILATERATION,
  TIME_NEUTRAL_TRILATERATION,
  BEST_ERROR_SIX_GAMMA,
  R_CHARGED,
  R_NEUTRAL,
  ENERGY_FOUR_GAMMA_TRI_KIN_FIT,
  ENERGY_FOUR_GAMMA_TRIANGLE,
  UNKNOWN
};

enum class HistogramType2D
{
  DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS,
  ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA,
  NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL,
  NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL,
  NEUTRAL_FOUR_GAMMA_TRI_KIN_FIT_VS_NEUTRAL_SIX_GAMMA,
  NEUTRAL_FOUR_GAMMA_TRIANGLE_VS_NEUTRAL_SIX_GAMMA,
  UNKNOWN
};

const std::vector<HistogramType> AllHistogramTypes = {
    HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS,
    HistogramType::ENERGY_SIX_GAMMA,
    HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS,
    HistogramType::ENERGY_FOUR_GAMMA,
    HistogramType::CHARGED_INV_MASS,
    HistogramType::CHI2_SIGNAL_KIN_FIT,
    HistogramType::DELTA_T_FIT,
    HistogramType::DELTA_T_TRILATERATION,
    HistogramType::TIME_CHARGED_TRILATERATION,
    HistogramType::TIME_NEUTRAL_TRILATERATION,
    HistogramType::BEST_ERROR_SIX_GAMMA,
    HistogramType::R_CHARGED,
    HistogramType::R_NEUTRAL
  };

const std::vector<HistogramType> RatioPlots = {
    HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS,
    HistogramType::ENERGY_FOUR_GAMMA,
    HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS,
    HistogramType::ENERGY_SIX_GAMMA
  };

const std::vector<std::pair<HistogramType, int>> HistogramTypesComparison = {
    {HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS, 7},
    {HistogramType::ENERGY_SIX_GAMMA, 7},
    {HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS, 4},
    {HistogramType::ENERGY_FOUR_GAMMA, 4},
    {HistogramType::CHARGED_INV_MASS, 4},
    {HistogramType::CHI2_SIGNAL_KIN_FIT, 0},
    {HistogramType::DELTA_T_FIT, 0},
    {HistogramType::BEST_ERROR_SIX_GAMMA, 7},
    {HistogramType::R_CHARGED, 0},
    {HistogramType::R_NEUTRAL, 0},
    {HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT, 4},
    {HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE, 4}
  };

const std::map<HistogramType, std::string> HistogramTypesComparisonNames = {
    {HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS, "Number of good clusters"},
    {HistogramType::ENERGY_SIX_GAMMA, "Number of good clusters"},
    {HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS, "Number of good clusters"},
    {HistogramType::ENERGY_FOUR_GAMMA, "Number of good clusters"},
    {HistogramType::CHARGED_INV_MASS, "Number of good clusters"},
    {HistogramType::CHI2_SIGNAL_KIN_FIT, "Number of good clusters"},
    {HistogramType::DELTA_T_FIT, "Number of good clusters"},
    {HistogramType::BEST_ERROR_SIX_GAMMA, "Number of good clusters"},
    {HistogramType::R_CHARGED, "Number of good clusters"},
    {HistogramType::R_NEUTRAL, "Number of good clusters"},
    {HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT, "Order of energy (descending)"},
    {HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE, "Order of energy (descending)"}
  };

const std::vector<HistogramType2D> AllHistogramTypes2D = {
    HistogramType2D::DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS,
    HistogramType2D::ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA,
    HistogramType2D::NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL,
    HistogramType2D::NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL,
    HistogramType2D::NEUTRAL_FOUR_GAMMA_TRI_KIN_FIT_VS_NEUTRAL_SIX_GAMMA,
    HistogramType2D::NEUTRAL_FOUR_GAMMA_TRIANGLE_VS_NEUTRAL_SIX_GAMMA
  };

struct HistoConfig
{
  std::string namePrefix;
  std::string titlePrefix;
  int bins;
  double xMin;
  double xMax;
};

struct HistoConfig2D
{
  std::string namePrefix;
  std::string titlePrefix;
  int xBins;
  double xMin;
  double xMax;
  int yBins;
  double yMin;
  double yMax;
};

const std::map<HistogramType, HistoConfig> HistoRegistry = {
    {HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS,
     {"h_invMassNeutralSix_", "Invariant Mass of Neutral Kaon (6 gammas);m^{inv}_{6#gamma} [MeV/c^{2}];Counts", 100, 0.0, 1000.0}},
    {HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS,
     {"h_invMassNeutralFour_", "Invariant Mass of Neutral Kaon (4 gammas);m^{inv}_{4#gamma} [MeV/c^{2}];Counts", 250, 0.0, 1000.0}},
    {HistogramType::CHARGED_INV_MASS,
     {"h_invMassCharged_", "Invariant Mass of Charged Kaon;m^{inv}_{K_{+-}} [MeV/c^{2}];Counts", 100, 490.0, 505.0}},
    {HistogramType::CHI2_SIGNAL_KIN_FIT,
     {"h_chi2SignalKinFit_", "Chi2 of Signal Kinematic Fit;#chi^{2};Counts", 100, 0.0, 100.0}},
    {HistogramType::DELTA_T_FIT,
     {"h_deltaTFit_", "Time difference t_{ch} - t_{ne};#Deltat [#tau_{S}];Counts", 467, -350.0, 350.0}},
    {HistogramType::DELTA_T_TRILATERATION,
     {"h_deltaTTrilateration_", "Time difference t_{ch} - t_{ne};#Deltat [#tau_{S}];Counts", 467, -350.0, 350.0}},
    {HistogramType::TIME_CHARGED_TRILATERATION,
     {"h_timeChargedTrilateration_", "Proper lifetime of K_{S}#rightarrow#pi^{+}#pi^{-};t_{ch} [#tau_{S}];Counts", 100, 0.0, 300.0}},
    {HistogramType::TIME_NEUTRAL_TRILATERATION,
     {"h_timeNeutralTrilateration_", "Proper lifetime of K_{L}#rightarrow#pi^{0}#pi^{0};t_{ne} [#tau_{S}];Counts", 100, 0.0, 300.0}},
    {HistogramType::BEST_ERROR_SIX_GAMMA,
     {"h_bestErrorSixGamma_", "Best Error of Six Gamma Fit;#sigma_{6#gamma} [cm^{2}];Counts", 100, 0.0, 3000.0}},
    {HistogramType::ENERGY_SIX_GAMMA,
     {"h_energySixGamma_", "Energy of Six Gamma System;E_{6#gamma} [MeV];Counts", 100, 0.0, 1000.0}},
    {HistogramType::ENERGY_FOUR_GAMMA,
     {"h_energyFourGamma_", "Energy of Four Gamma System;E_{4#gamma} [MeV];Counts", 100, 0.0, 1000.0}},
    {HistogramType::R_CHARGED,
     {"h_rCharged_", "R_{charged};R_{charged} [cm];Counts", 100, 0.0, 10.0}},
    {HistogramType::R_NEUTRAL,
     {"h_rNeutral_", "R_{neutral};R_{neutral} [cm];Counts", 100, 0.0, 300.0}},
    {HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT,
     {"h_energyFourGammaTriKinFit_", "Energy of Four Gamma System (Tri-Kin Fit);E_{4#gamma} [MeV];Counts", 100, -100.0, 100.0}},
    {HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE,
     {"h_energyFourGammaTriangle_", "Energy of Four Gamma System (Triangle);E_{4#gamma} [MeV];Counts", 100, -100.0, 100.0}}};

const std::map<HistogramType2D, HistoConfig2D> HistoRegistry2D = {
    {HistogramType2D::DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS,
     {"h_deltaTFit_vs_invMassNeutralFour_", "Time difference t_{ch} - t_{ne} vs Invariant Mass of Neutral Kaon (4 gammas);#Deltat [#tau_{S}];m^{inv}_{4#gamma} [MeV/c^{2}]", 100, -300.0, 50.0, 100, 300.0, 600.0}},
    {HistogramType2D::ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA,
     {"h_energySixGamma_vs_energyFourGamma_", "Energy of Six Gamma System vs Energy of Four Gamma System;E_{4#gamma} [MeV];E_{6#gamma} [MeV]", 100, 200.0, 800.0, 100, 200.0, 800.0}},
    {HistogramType2D::NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL,
     {"h_invMassNeutralSix_vs_rNeutral_", "Invariant Mass of Neutral Kaon (6 gammas) vs R_{neutral};R_{neutral} [cm];m^{inv}_{6#gamma} [MeV/c^{2}]", 100, 0.0, 300.0, 100, 0.0, 1000.0}},
    {HistogramType2D::NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL,
     {"h_invMassNeutralFour_vs_rNeutral_", "Invariant Mass of Neutral Kaon (4 gammas) vs R_{neutral};R_{neutral} [cm];m^{inv}_{4#gamma} [MeV/c^{2}]", 100, 0.0, 300.0, 100, 0.0, 1000.0}},
    {HistogramType2D::NEUTRAL_FOUR_GAMMA_TRI_KIN_FIT_VS_NEUTRAL_SIX_GAMMA,
     {"h_energyFourGammaTriKinFit_vs_energySixGamma_", "Energy of Four Gamma System (Tri-Kin Fit) vs Energy of Six Gamma System;E_{4#gamma} [MeV];E_{6#gamma} [MeV]", 100, 0.0, 500.0, 100, 0.0, 500.0}},
    {HistogramType2D::NEUTRAL_FOUR_GAMMA_TRIANGLE_VS_NEUTRAL_SIX_GAMMA,
     {"h_energyFourGammaTriangle_vs_energySixGamma_", "Energy of Four Gamma System (Triangle) vs Energy of Six Gamma System;E_{4#gamma} [MeV];E_{6#gamma} [MeV]", 100, 0.0, 500.0, 100, 0.0, 500.0}}};

int three_pi0_control_sample(const std::string &host, const std::string &hypothesis, int fileNumber, int step, double clusterEnergyCut = 0.0, bool saveRootFile = true)
{
  gROOT->SetBatch(kTRUE);
  gErrorIgnoreLevel = kSysError;
  KLOE::setGlobalStyle();
  gStyle->SetOptStat(0);

  KLOE::BRCorrectionFactors corr_factors_br;

  ErrorHandling::ErrorLogs logger("logs/");
  Utils::InitializeVariables(logger);
  KLOE::interference interf;

  TChain *chain = new TChain("h1");
  KloeTools::LoadHypothesisChains(chain, host, hypothesis, fileNumber);

  TTreeReader reader(chain);

  std::string img_path = "img/three_pi0_efficiency_corr/step_" + std::to_string(step) + "/";
  gSystem->mkdir(img_path.c_str(), kTRUE);

  std::cout << "[+] Total entries in chain: " << reader.GetEntries(true) << std::endl;

  TTreeReaderValue<int> mcflag(reader, "mcflag");
  TTreeReaderValue<int> mctruth(reader, "mctruth");

  TTreeReaderArray<double> KnerecSix(reader, "KnerecSix");
  TTreeReaderArray<double> Knerec(reader, "Knerec");
  TTreeReaderArray<double> KnerecTriangle(reader, "KnerecTriangle");
  TTreeReaderArray<double> KnerecFit(reader, "KnerecFit");
  TTreeReaderArray<double> Kchrec(reader, "Kchrec");
  TTreeReaderArray<double> Kchboost(reader, "Kchboost");
  TTreeReaderArray<double> KchrecFit(reader, "KchrecFit");
  TTreeReaderArray<double> KchrecClosest(reader, "KchrecClosest");
  TTreeReaderArray<double> trk1(reader, "trk1");
  TTreeReaderArray<double> trk2(reader, "trk2");
  TTreeReaderArray<double> pi01Fit(reader, "pi01Fit");
  TTreeReaderArray<double> pi02Fit(reader, "pi02Fit");

  TTreeReaderArray<double> gammaMomTriKinFit1(reader, "gammaMomTriangle1");
  TTreeReaderArray<double> gammaMomTriKinFit2(reader, "gammaMomTriangle2");
  TTreeReaderArray<double> gammaMomTriKinFit3(reader, "gammaMomTriangle3");
  TTreeReaderArray<double> gammaMomTriKinFit4(reader, "gammaMomTriangle4");

  TTreeReaderArray<double> gammaMomTriangle1(reader, "gammaMomTriangleTotal1");
  TTreeReaderArray<double> gammaMomTriangle2(reader, "gammaMomTriangleTotal2");
  TTreeReaderArray<double> gammaMomTriangle3(reader, "gammaMomTriangleTotal3");
  TTreeReaderArray<double> gammaMomTriangle4(reader, "gammaMomTriangleTotal4");

  TTreeReaderArray<double> photonSix1(reader, "photonSix1");
  TTreeReaderArray<double> photonSix2(reader, "photonSix2");
  TTreeReaderArray<double> photonSix3(reader, "photonSix3");
  TTreeReaderArray<double> photonSix4(reader, "photonSix4");
  TTreeReaderArray<double> photonSix5(reader, "photonSix5");
  TTreeReaderArray<double> photonSix6(reader, "photonSix6");

  TTreeReaderValue<double> Bx(reader, "Bx");
  TTreeReaderValue<double> By(reader, "By");
  TTreeReaderValue<double> Bz(reader, "Bz");
  TTreeReaderValue<double> minv4gam(reader, "minv4gam");

  TTreeReaderArray<int> g4takenTriangle(reader, "g4takenTriangle");
  TTreeReaderArray<int> g4takenTriKinFit(reader, "g4takenTriKinFit");
  TTreeReaderArray<int> g6takenSix(reader, "g6takenSix");

  TTreeReaderValue<int> goodClustersTriangleSize(reader, "goodClustersTriangleSize");
  TTreeReaderValue<int> goodClustersTriKinFitSize(reader, "goodClustersTriKinFitSize");
  TTreeReaderValue<int> goodClustersSixSize(reader, "goodClustersSixSize");

  TTreeReaderValue<double> time_ch_CM_signal_fit(reader, "KaonChTimeCMSignalFit");
  TTreeReaderValue<double> time_ne_CM_signal_fit(reader, "KaonNeTimeCMSignalFit");
  TTreeReaderValue<double> time_ch_CM_trikin_fit(reader, "KaonChTimeCMBoostTriFit");
  TTreeReaderValue<double> time_ne_CM_trikin_fit(reader, "KaonNeTimeCMBoostTriFit");
  TTreeReaderValue<double> time_ch_CM_MC(reader, "KaonChTimeCMMC");
  TTreeReaderValue<double> time_ne_CM_MC(reader, "KaonNeTimeCMMC");

  TTreeReaderValue<double> Chi2SignalKinFit(reader, "Chi2SignalKinFit");
  TTreeReaderValue<double> bestErrorSixGamma(reader, "bestErrorSixGamma");

  reader.SetEntry(0);

  // TH1 defs
  // inv masses
  std::map<HistogramType, std::map<std::string, TH1 *>> histograms1D;
  std::map<HistogramType, std::unordered_map<int, TH1 *>> histogramsComparison;
  std::map<HistogramType2D, std::map<std::string, TH2 *>> histograms2D;

  for (const auto &histType : AllHistogramTypes)
    for (const auto &ch : KLOE::channName)
    {
      std::string channName_str = (std::string)ch.second;
      const auto &config = HistoRegistry.at(histType);
      histograms1D[histType][channName_str] = new TH1F((config.namePrefix + channName_str).c_str(), config.titlePrefix.c_str(), config.bins, config.xMin, config.xMax);
    }

  for (const auto &histType : HistogramTypesComparison)
    for (Int_t i = 0; i < histType.second; ++i)
    {
      const auto &config = HistoRegistry.at(histType.first);
      histogramsComparison[histType.first][i] = new TH1F((config.namePrefix + "comparison_" + std::to_string(i)).c_str(), config.titlePrefix.c_str(), config.bins, config.xMin, config.xMax);
    }

  for (const auto &histType2D : AllHistogramTypes2D)
    for (const auto &ch : KLOE::channName)
    {
      std::string channName_str = (std::string)ch.second;
      const auto &config = HistoRegistry2D.at(histType2D);
      histograms2D[histType2D][channName_str] = new TH2F((config.namePrefix + channName_str).c_str(), config.titlePrefix.c_str(),
                                                         config.xBins, config.xMin, config.xMax,
                                                         config.yBins, config.yMin, config.yMax);
    }

  std::cout << "[+] Starting event loop..." << std::endl;

  // ─── Elipsa cięć ──────────────────────────────────────────────────────────
  double u0 = -92.9524, v0 = 7.1644, su = 33.7633, sv = 42.0163, ecorr = 0.556;
  auto ellipse_cut = [=](double u, double v)
  {
    double du = u - u0, dv = v - v0;
    double inv = 1.0 / (1.0 - ecorr * ecorr);
    double d2 = inv * (du * du / (su * su) + dv * dv / (sv * sv) - 2 * ecorr * du * dv / (su * sv));
    return std::sqrt(std::max(0.0, d2)) > 2.5;
  };

  // SIGNAL hypothesis
  Double_t pi0Mass1_mean = 134.83240924168848,
           pi0Mass1_sigma = 3.402793221980809,
           pi0Mass2_mean = 134.87134080668446,
           pi0Mass2_sigma = 3.22758797811996,
           rho = -0.3399659203793453;

  auto u = [&]()
  {
    return ((pi01Fit[5] - pi0Mass1_mean) + (pi02Fit[5] - pi0Mass2_mean)) / std::sqrt(2);
  };

  auto v = [&]()
  {
    return ((pi01Fit[5] - pi0Mass1_mean) - (pi02Fit[5] - pi0Mass2_mean)) / std::sqrt(2);
  };

  std::map<std::string, int> channelCounts;

  int mcFilesCount = KloeTools::countFiles(chain, true);
  int dataFilesCount = KloeTools::countFiles(chain, false);
  double luminosityCorrFactor = 1.358951726;//(double)dataFilesCount / (double)mcFilesCount;

  int threeInitialEvents = chain->GetEntries("mcflag==1 && (mctruth == -1 || mctruth == 0 || mctruth == 4)");
  int threeEventsAfterErrors = chain->GetEntries("mcflag==1 && (mctruth == 0 || mctruth == 4)");
  int threeEventsAfterSelection = chain->GetEntries("mcflag==1 && (mctruth == 4)");

  std::cout << "[+] Number of MC files: " << mcFilesCount << std::endl;
  std::cout << "[+] Number of Data files: " << dataFilesCount << std::endl;
  std::cout << "[+] Luminosity correction factor: " << luminosityCorrFactor << std::endl;
  std::cout << "[+] Initial events (mcflag==1 && (mctruth == -1 || mctruth == 0 || mctruth == 4)): " << threeInitialEvents << std::endl;
  std::cout << "[+] Events after removing errors (mcflag==1 && (mctruth == 0 || mctruth == 4)): " << threeEventsAfterErrors << std::endl;
  std::cout << "[+] Events after selection (mcflag==1 && (mctruth == 4)): " << threeEventsAfterSelection << std::endl;

  int chosenMctruthComparison = 4;
  double cluEnergyThreshold = clusterEnergyCut; // MeV

  std::map<int, int> goodClustersFourKinFitCounts;
  std::map<int, int> goodClustersSixCounts;
  std::map<int, int> goodClustersTriangleCounts;

  while (reader.Next())
  {
    bool isEvent = (*mcflag == 1 && (*mctruth != 0 && *mctruth != -1)) || *mcflag == 0;

    double invMassChCentered = Kchrec[5] - 497.605; // Mass of charged kaon in MeV/c^2
    bool signalCut = true;
    
    if (step >= 1)
      signalCut = abs(invMassChCentered) < 3 * 0.879;

    bool globalCuts = KloeTools::PassesGlobalCuts(KchrecFit, KnerecFit, Knerec, KchrecClosest,
                                                  trk1, trk2,
                                                  *Bx, *By, *Bz, *minv4gam, KnerecSix[5], ellipse_cut, "THREE_PI0", step);

    if (step >= 5)
      signalCut = signalCut && (abs(u()) <= 8.085754304 && abs(v()) <= 11.514665004);

    if (step >= 6)
      signalCut = signalCut && (*Chi2SignalKinFit < 30.0);
    

    bool clusterEnergyCut = gammaMomTriKinFit1[3] >= cluEnergyThreshold &&         
                            gammaMomTriKinFit2[3] >= cluEnergyThreshold &&
                            gammaMomTriKinFit3[3] >= cluEnergyThreshold && 
                            gammaMomTriKinFit4[3] >= cluEnergyThreshold;

    if (!isEvent)
      continue;

    double R_charged = std::sqrt(Kchrec[6] * Kchrec[6] + Kchrec[7] * Kchrec[7] + Kchrec[8] * Kchrec[8]);
    double R_neutral = std::sqrt(KnerecSix[6] * KnerecSix[6] + KnerecSix[7] * KnerecSix[7] + KnerecSix[8] * KnerecSix[8]);
    double R_neutral_triangle = std::sqrt(KnerecTriangle[6] * KnerecTriangle[6] + KnerecTriangle[7] * KnerecTriangle[7] + KnerecTriangle[8] * KnerecTriangle[8]);

    if (!signalCut || !globalCuts)
      continue;

    std::vector<double> clusterEnergies = {gammaMomTriKinFit1[3], 
                                           gammaMomTriKinFit2[3], 
                                           gammaMomTriKinFit3[3], 
                                           gammaMomTriKinFit4[3]};
    
    std::vector<double> clusterEnergiesTriangle = {gammaMomTriangle1[3], 
                                                   gammaMomTriangle2[3], 
                                                   gammaMomTriangle3[3], 
                                                   gammaMomTriangle4[3]};

    std::vector<double> clusterEnergiesSix = {photonSix1[3], 
                                           photonSix2[3], 
                                           photonSix3[3], 
                                           photonSix4[3],
                                           photonSix5[3],
                                           photonSix6[3]};

    std::sort(clusterEnergies.begin(), clusterEnergies.end(), std::greater<double>());
    std::sort(clusterEnergiesTriangle.begin(), clusterEnergiesTriangle.end(), std::greater<double>());
    std::sort(clusterEnergiesSix.begin(), clusterEnergiesSix.end(), std::greater<double>());

    if (!clusterEnergyCut)
      continue;

    std::string channel = (std::string)KLOE::channName.at(*mctruth);

    channelCounts[channel]++;

    double DeltaTFit = *time_ch_CM_signal_fit - *time_ne_CM_signal_fit;
    double DeltaTTriKinFit = *time_ch_CM_trikin_fit - *time_ne_CM_trikin_fit;

    histograms1D[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][channel]->Fill(KnerecSix[5]);
    histograms1D[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][channel]->Fill(*minv4gam);
    histograms1D[HistogramType::CHARGED_INV_MASS][channel]->Fill(Kchrec[5]);
    histograms1D[HistogramType::CHI2_SIGNAL_KIN_FIT][channel]->Fill(*Chi2SignalKinFit);
    histograms1D[HistogramType::DELTA_T_FIT][channel]->Fill(DeltaTFit);
    histograms1D[HistogramType::DELTA_T_TRILATERATION][channel]->Fill(DeltaTTriKinFit);
    histograms1D[HistogramType::BEST_ERROR_SIX_GAMMA][channel]->Fill(*bestErrorSixGamma);
    histograms1D[HistogramType::ENERGY_SIX_GAMMA][channel]->Fill(KnerecSix[3]);
    histograms1D[HistogramType::ENERGY_FOUR_GAMMA][channel]->Fill(Knerec[3]);
    histograms1D[HistogramType::R_CHARGED][channel]->Fill(R_charged);
    histograms1D[HistogramType::R_NEUTRAL][channel]->Fill(R_neutral);
    histograms1D[HistogramType::TIME_CHARGED_TRILATERATION][channel]->Fill(*time_ch_CM_trikin_fit);
    histograms1D[HistogramType::TIME_NEUTRAL_TRILATERATION][channel]->Fill(*time_ne_CM_trikin_fit);

    if (*mctruth == chosenMctruthComparison)
    {
      if (*goodClustersTriKinFitSize == 4)
        histogramsComparison[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][0]->Fill(*minv4gam);
      if (*goodClustersTriKinFitSize == 3)
        histogramsComparison[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][1]->Fill(*minv4gam);
      if (*goodClustersTriKinFitSize == 2)
        histogramsComparison[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][2]->Fill(*minv4gam);
      if (*goodClustersTriKinFitSize == 1)
        histogramsComparison[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][3]->Fill(*minv4gam);

      if (*goodClustersTriKinFitSize == 4)
        histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA][0]->Fill(Knerec[3]);
      if (*goodClustersTriKinFitSize == 3)
        histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA][1]->Fill(Knerec[3]);
      if (*goodClustersTriKinFitSize == 2)
        histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA][2]->Fill(Knerec[3]);
      if (*goodClustersTriKinFitSize == 1)
        histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA][3]->Fill(Knerec[3]);

      if (*goodClustersTriKinFitSize == 4)
        histogramsComparison[HistogramType::CHARGED_INV_MASS][0]->Fill(Kchrec[5]);
      if (*goodClustersTriKinFitSize == 3)
        histogramsComparison[HistogramType::CHARGED_INV_MASS][1]->Fill(Kchrec[5]);
      if (*goodClustersTriKinFitSize == 2)
        histogramsComparison[HistogramType::CHARGED_INV_MASS][2]->Fill(Kchrec[5]);
      if (*goodClustersTriKinFitSize == 1)
        histogramsComparison[HistogramType::CHARGED_INV_MASS][3]->Fill(Kchrec[5]);

      if (*goodClustersSixSize == 6)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][0]->Fill(*bestErrorSixGamma);
      if (*goodClustersSixSize == 5)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][1]->Fill(*bestErrorSixGamma);
      if (*goodClustersSixSize == 4)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][2]->Fill(*bestErrorSixGamma);
      if (*goodClustersSixSize == 3)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][3]->Fill(*bestErrorSixGamma);
      if (*goodClustersSixSize == 2)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][4]->Fill(*bestErrorSixGamma);
      if (*goodClustersSixSize == 1)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][5]->Fill(*bestErrorSixGamma);
      if (*goodClustersSixSize == 0)
        histogramsComparison[HistogramType::BEST_ERROR_SIX_GAMMA][6]->Fill(*bestErrorSixGamma);

      if (*goodClustersSixSize == 6)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][0]->Fill(KnerecSix[5]);
      if (*goodClustersSixSize == 5)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][1]->Fill(KnerecSix[5]);
      if (*goodClustersSixSize == 4)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][2]->Fill(KnerecSix[5]);
      if (*goodClustersSixSize == 3)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][3]->Fill(KnerecSix[5]);
      if (*goodClustersSixSize == 2)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][4]->Fill(KnerecSix[5]);
      if (*goodClustersSixSize == 1)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][5]->Fill(KnerecSix[5]);
      if (*goodClustersSixSize == 0)
        histogramsComparison[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][6]->Fill(KnerecSix[5]);

      if (*goodClustersSixSize == 6)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][0]->Fill(KnerecSix[3]);
      if (*goodClustersSixSize == 5)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][1]->Fill(KnerecSix[3]);
      if (*goodClustersSixSize == 4)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][2]->Fill(KnerecSix[3]);
      if (*goodClustersSixSize == 3)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][3]->Fill(KnerecSix[3]);
      if (*goodClustersSixSize == 2)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][4]->Fill(KnerecSix[3]);
      if (*goodClustersSixSize == 1)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][5]->Fill(KnerecSix[3]);
      if (*goodClustersSixSize == 0)
        histogramsComparison[HistogramType::ENERGY_SIX_GAMMA][6]->Fill(KnerecSix[3]);

      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT][0]->Fill(clusterEnergies[0] - clusterEnergiesSix[0]);
      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT][1]->Fill(clusterEnergies[1] - clusterEnergiesSix[1]);
      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT][2]->Fill(clusterEnergies[2] - clusterEnergiesSix[2]);
      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRI_KIN_FIT][3]->Fill(clusterEnergies[3] - clusterEnergiesSix[3]);

      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE][0]->Fill(clusterEnergiesTriangle[0] - clusterEnergiesSix[0]);
      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE][1]->Fill(clusterEnergiesTriangle[1] - clusterEnergiesSix[1]);
      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE][2]->Fill(clusterEnergiesTriangle[2] - clusterEnergiesSix[2]);
      histogramsComparison[HistogramType::ENERGY_FOUR_GAMMA_TRIANGLE][3]->Fill(clusterEnergiesTriangle[3] - clusterEnergiesSix[3]);
    }

    histograms2D[HistogramType2D::DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS][channel]->Fill(DeltaTFit, *minv4gam);
    histograms2D[HistogramType2D::ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA][channel]->Fill(Knerec[3], KnerecSix[3]);
    histograms2D[HistogramType2D::NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL][channel]->Fill(R_neutral, KnerecSix[5]);
    histograms2D[HistogramType2D::NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL][channel]->Fill(R_neutral, *minv4gam);

    histograms2D[HistogramType2D::NEUTRAL_FOUR_GAMMA_TRI_KIN_FIT_VS_NEUTRAL_SIX_GAMMA][channel]->Fill(clusterEnergies[0], clusterEnergiesSix[0]);
    histograms2D[HistogramType2D::NEUTRAL_FOUR_GAMMA_TRIANGLE_VS_NEUTRAL_SIX_GAMMA][channel]->Fill(clusterEnergiesTriangle[0], clusterEnergiesSix[0]);

    if (*mctruth == chosenMctruthComparison)
    {
      goodClustersFourKinFitCounts[*goodClustersTriKinFitSize]++;
      goodClustersSixCounts[*goodClustersSixSize]++;
      goodClustersTriangleCounts[*goodClustersTriangleSize]++;
    }
  }

  std::cout << "[+] Event loop finished. Writing histograms to files..." << std::endl;
  std::cout << "[+] Making MC sum" << std::endl;

  for (const auto &histType : AllHistogramTypes)
  {
    const auto &config = HistoRegistry.at(histType);
    TH1F *hSum = new TH1F((config.namePrefix + "MC_SUM").c_str(), config.titlePrefix.c_str(), config.bins, config.xMin, config.xMax);

    for (const auto &ch : KLOE::channName)
    {
      std::string channName_str = (std::string)ch.second;

      if (channName_str == "Data" || channName_str == "MC sum")
        continue;

      histograms1D[histType][channName_str]->Scale(corr_factors_br.BRcorrectionFactors[channName_str] * luminosityCorrFactor); // Normalizacja do 1/3, aby uwzględnić trzy kanały
      hSum->Add(histograms1D[histType][channName_str]);
    }

    histograms1D[histType]["MC sum"] = hSum;
    histograms1D[histType]["MC sum"]->SetLineColor(KLOE::channColor.at("MC sum"));
  }

  for (const auto &histType2D : AllHistogramTypes2D)
  {
    const auto &config = HistoRegistry2D.at(histType2D);
    TH2F *hSum2D = new TH2F((config.namePrefix + "MC_SUM").c_str(), config.titlePrefix.c_str(),
                            config.xBins, config.xMin, config.xMax,
                            config.yBins, config.yMin, config.yMax);

    for (const auto &ch : KLOE::channName)
    {
      std::string channName_str = (std::string)ch.second;

      if (channName_str == "Data" || channName_str == "MC sum")
        continue;

      histograms2D[histType2D][channName_str]->Scale(corr_factors_br.BRcorrectionFactors[channName_str] * luminosityCorrFactor); // Normalizacja do 1/3, aby uwzględnić trzy kanały
      hSum2D->Add(histograms2D[histType2D][channName_str]);
    }

    histograms2D[histType2D]["MC sum"] = hSum2D;
    histograms2D[histType2D]["MC sum"]->SetLineColor(KLOE::channColor.at("MC sum"));
  }

  // ─── Rysowanie histogramów i zapisywanie do plików ─────────────────────────────

  std::map<std::string, TF1> fitFunctions;
  fitFunctions["Data"] = TF1("double_gaus_func_data", double_gaus, 100.0, 500.0, 5);
  fitFunctions["MC sum"] = TF1("double_gaus_func_mc_sum", double_gaus, 100.0, 500.0, 5);

  // Opened root file to store results
  TString outputFileName = "results/control_sample_corr_factors/control_sample_corr_factors.root";
  TFile *outputFilePtr = nullptr;

  if (saveRootFile)
  {
    if (gSystem->AccessPathName(outputFileName))
      outputFilePtr = new TFile(outputFileName, "RECREATE");
    else
      outputFilePtr = new TFile(outputFileName, "UPDATE");
  }

  if (outputFilePtr) outputFilePtr->cd();
  if (outputFilePtr) outputFilePtr->mkdir("three_pi0");
  if (outputFilePtr) outputFilePtr->cd("three_pi0");

  if (outputFilePtr) outputFilePtr->mkdir("three_pi0/histograms1D");
  if (outputFilePtr) outputFilePtr->cd("three_pi0/histograms1D");
  for (const auto &histType : AllHistogramTypes)
  {
    const auto &config = HistoRegistry.at(histType);

    // 1. Zbierz wszystkie histogramy dla danego typu do wektora par {nazwa_kanału, wskaźnik_na_histogram}
    std::vector<std::pair<std::string, TH1 *>> sortedHistos;
    for (const auto &ch : KLOE::channName)
    {
      std::string channName_str = (std::string)ch.second;

      histograms1D[histType][channName_str]->SetLineColor(KLOE::channColor.at(channName_str));
      sortedHistos.push_back({channName_str, histograms1D[histType][channName_str]});
    }

    // 2. Posortuj wektor malejąco według maksymalnej wartości binu (peaku)
    std::sort(sortedHistos.begin(), sortedHistos.end(), [](const auto &a, const auto &b)
              {
      // GetMaximum() zwraca wartość najwyższego peaku w histogramie
      return a.second->GetMaximum() > b.second->GetMaximum(); });

    // 3. Utwórz nowy TCanvas i narysuj posortowane histogramy
    TCanvas *c = new TCanvas((config.namePrefix + "canvas").c_str(), (config.titlePrefix + " Canvas").c_str(), 800, 600);
    c->SetRightMargin(0.2); // Dostosowanie marginesu prawego, aby legenda nie nachodziła na histogram
    c->cd();
    TLegend *legend = new TLegend(0.83, 0.4, 0.98, 0.9);

    for (size_t i = 0; i < sortedHistos.size(); ++i)
    {
      // Wersja zgodna z C++11 (zamiast structured binding)
      const std::string &channName_str = sortedHistos[i].first;
      TH1 *histo = sortedHistos[i].second;

      // if (histType == HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS && (channName_str == "Data" || channName_str == "MC sum"))
      // {
      //   double A1 = histo->GetMaximum() * 0.8; // Amplituda pierwszego gaussa
      //   double A2 = histo->GetMaximum() * 0.2; // Amplituda drugiego gaussa
      //   double mean = histo->GetMean(); // Średnia wartość histogramu
      //   double sigma1 = histo->GetRMS(); // Odchylenie standardowe histogram
      //   double sigma2 = histo->GetRMS() * 1.5; // Odchylenie standardowe drugiego gaussa (przykładowo większe)

      //   fitFunctions[channName_str].SetParameters(A1, sigma1, A2, sigma2, mean); // Ustawienie początkowych parametrów dopasowania

      //   histo->Fit(&fitFunctions[channName_str], "RME"); // Dopasowanie gaussowskie dla danych i sumy MC
      // }

      if (i == 0)
      {
        histo->GetYaxis()->SetRangeUser(0, histo->GetMaximum() * 1.2); // Ustawienie zakresu osi Y na podstawie najwyższego peaku

        if (channName_str == "Data")
          histo->Draw("PE1");
        else
          histo->Draw("HIST");
      }
      else
      {
        if (channName_str == "Data")
          histo->Draw("PE1 SAME");
        else
          histo->Draw("HIST SAME");
      }

      if (channName_str == "Data")
        legend->AddEntry(histo, channName_str.c_str(), "lep");
      else
        legend->AddEntry(histo, channName_str.c_str(), "l");
    }

    legend->Draw();
    c->SaveAs((img_path + config.namePrefix + "canvas.svg").c_str());
    if (outputFilePtr) c->Write("", TObject::kOverwrite); // Zapisz canvas do pliku root

    legend->Clear();
  }

  if (outputFilePtr) outputFilePtr->mkdir("three_pi0/histograms2D");
  if (outputFilePtr) outputFilePtr->cd("three_pi0/histograms2D");

  // Drawing 2D histograms
  for (const auto &histType2D : AllHistogramTypes2D)
  {
    const auto &config = HistoRegistry2D.at(histType2D);

    for (const auto &ch : KLOE::channName)
    {
      std::string channName_str = (std::string)ch.second;

      TCanvas *c2D = new TCanvas((config.namePrefix + channName_str + "_canvas").c_str(), (config.titlePrefix + " Canvas").c_str(), 800, 600);
      c2D->cd();
      histograms2D[histType2D][channName_str]->SetLineColor(KLOE::channColor.at(channName_str));
      histograms2D[histType2D][channName_str]->Draw("COLZ");
      c2D->SaveAs((img_path + config.namePrefix + channName_str + "_canvas.svg").c_str());
      if (outputFilePtr) c2D->Write("", TObject::kOverwrite); // Zapisz canvas do pliku root
    }
  }

  if (outputFilePtr) outputFilePtr->mkdir("three_pi0/histogramsComparison");
  if (outputFilePtr) outputFilePtr->cd("three_pi0/histogramsComparison");

  // Drawing comparisons
  for (const auto &histType : HistogramTypesComparison)
  {
    const auto &config = HistoRegistry.at(histType.first);

    TCanvas *cComp = new TCanvas((config.namePrefix + "comparison_canvas").c_str(), (config.titlePrefix + " Comparison Canvas").c_str(), 800, 600);
    cComp->cd();
    TLegend *legendComp = new TLegend(0.7, 0.7, 0.9, 0.9);
    legendComp->SetHeader(HistogramTypesComparisonNames.at(histType.first).c_str(), "C"); // Set header for the legend

    double maxComparison = 0.0;
    for (Int_t i = 0; i < histType.second; ++i)
    {
      TH1 *histoComp = histogramsComparison[histType.first][i];
      if (histoComp)
        maxComparison = std::max(maxComparison, histoComp->GetMaximum());
    }

    const double yMaxComparison = (maxComparison > 0.0) ? maxComparison * 1.2 : 1.0;

    for (Int_t i = 0; i < histType.second; ++i)
    {
      TH1 *histoComp = histogramsComparison[histType.first][i];
      histoComp->SetLineColor(KLOE::channColor.at(KLOE::channName.at(chosenMctruthComparison))); // Set color for comparison histogram
      histoComp->SetLineStyle(i + 1); // Different line styles for each comparison histogram

      if (i == 0)
      {
        histoComp->GetYaxis()->SetRangeUser(0, yMaxComparison);
        histoComp->Draw("HIST");
      }
      else
      {
        histoComp->Draw("HIST SAME");
      }

      legendComp->AddEntry(histoComp, (std::to_string(6-i)).c_str(), "l");
    }

    legendComp->Draw();
    cComp->SaveAs((img_path + config.namePrefix + "comparison_canvas.svg").c_str());
    if (outputFilePtr) cComp->Write("", TObject::kOverwrite); // Zapisz canvas do pliku root

    legendComp->Clear();
  }

  channelCounts["MC sum"] = 0;
  for (const auto &ch : KLOE::channName)
  {
    std::string channName_str = (std::string)ch.second;

    if (channName_str != "Data")
      std::cout << "[+] Channel: " << channName_str << ", Count: " << int(channelCounts[channName_str]) << std::endl;
    else
      std::cout << "[+] Channel: " << channName_str << ", Count: " << int(channelCounts[channName_str]) << std::endl;

    if (channName_str != "Data" && channName_str != "MC sum")
      channelCounts["MC sum"] += int(channelCounts[channName_str]);
  }

  double ThreePi0Efficiency = (double)channelCounts["3pi0"] / (double)threeEventsAfterSelection;
  double ThreePi0Purity = (double)channelCounts["3pi0"] / (double)channelCounts["MC sum"];

  std::cout << std::endl;
  std::cout << std::fixed << std::setprecision(4);
  std::cout << "[+] Cut step: " << step << std::endl;
  std::cout << "[+] ThreePi0 Efficiency: " << ThreePi0Efficiency * 100 << "%" << std::endl;
  std::cout << "[+] ThreePi0 Purity: " << ThreePi0Purity * 100 << "%" << std::endl;

  // Calculating corrections based on the four gamma inv mass distribution
  histograms1D[HistogramType::CHARGED_INV_MASS]["MC sum"]->Sumw2();
  histograms1D[HistogramType::CHARGED_INV_MASS]["Data"]->Sumw2();
  TH1 *dataWithoutBackground = (TH1*)histograms1D[HistogramType::CHARGED_INV_MASS]["Data"]->Clone("data_without_background");
  TH1 *mcSumWithout3pi0 = (TH1*)histograms1D[HistogramType::CHARGED_INV_MASS]["MC sum"]->Clone("mc_sum_without_3pi0");

  mcSumWithout3pi0->Add(histograms1D[HistogramType::CHARGED_INV_MASS]["3pi0"], -1.0);
  dataWithoutBackground->Add(mcSumWithout3pi0, -1.0);

  Double_t dataIntegral = dataWithoutBackground->Integral(0, dataWithoutBackground->GetNbinsX() + 1);
  Double_t mcSumIntegral = histograms1D[HistogramType::CHARGED_INV_MASS]["3pi0"]->Integral(0, histograms1D[HistogramType::CHARGED_INV_MASS]["3pi0"]->GetNbinsX() + 1);

  Double_t plainCorrectionFactor = 1.0;//(mcSumIntegral > 0) ? dataIntegral / mcSumIntegral : 1.0;

  std::cout << "[+] Plain correction factor: " << plainCorrectionFactor << std::endl;

  TH1 *corrFactors = (TH1 *)dataWithoutBackground->Clone("correction_factors");
  corrFactors->Divide(dataWithoutBackground, histograms1D[HistogramType::CHARGED_INV_MASS]["3pi0"], 1.0, plainCorrectionFactor);

  int numBins = corrFactors->GetNbinsX();

  // The same for delta t trilateration
  histograms1D[HistogramType::DELTA_T_TRILATERATION]["MC sum"]->Sumw2();
  histograms1D[HistogramType::DELTA_T_TRILATERATION]["Data"]->Sumw2();
  TH1 *dataWithoutBackgroundDT = (TH1*)histograms1D[HistogramType::DELTA_T_TRILATERATION]["Data"]->Clone("data_without_background_dt");
  TH1 *mcSumWithoutThreeDT = (TH1*)histograms1D[HistogramType::DELTA_T_TRILATERATION]["MC sum"]->Clone("mc_sum_without_three_dt");

  mcSumWithoutThreeDT->Add(histograms1D[HistogramType::DELTA_T_TRILATERATION]["3pi0"], -1.0);
  dataWithoutBackgroundDT->Add(mcSumWithoutThreeDT, -1.0);
  TH1 *corrFactorsDT = (TH1 *)dataWithoutBackgroundDT->Clone("correction_factors_dt");
  corrFactorsDT->Divide(dataWithoutBackgroundDT, histograms1D[HistogramType::DELTA_T_TRILATERATION]["3pi0"]);

  // The same for charged time
  histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["MC sum"]->Sumw2();
  histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["Data"]->Sumw2();
  TH1 *dataWithoutBackgroundChargedTime = (TH1*)histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["Data"]->Clone("data_without_background_charged_time");
  TH1 *mcSumWithoutThreeChargedTime = (TH1*)histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["MC sum"]->Clone("mc_sum_without_three_charged_time");

  mcSumWithoutThreeChargedTime->Add(histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["3pi0"], -1.0);
  dataWithoutBackgroundChargedTime->Add(mcSumWithoutThreeChargedTime, -1.0);
  TH1 *corrFactorsChargedTime = (TH1 *)dataWithoutBackgroundChargedTime->Clone("correction_factors_charged_time");
  corrFactorsChargedTime->Divide(dataWithoutBackgroundChargedTime, histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["3pi0"]);

  if (outputFilePtr) outputFilePtr->mkdir("three_pi0/correction_factors");
  if (outputFilePtr) outputFilePtr->cd("three_pi0/correction_factors");

  TCanvas *cCorr = new TCanvas("cCorr", "Correction Factors Canvas", 800, 600);
  corrFactors->SetLineColor(KLOE::channColor.at("Data"));
  corrFactors->GetYaxis()->SetRangeUser(0, corrFactors->GetMaximum() * 1.2);
  corrFactors->GetYaxis()->SetTitle("Weight [-]");
  corrFactors->Draw("PE1");
  cCorr->SaveAs((img_path + "correction_factors.svg").c_str());
  if (outputFilePtr) cCorr->Write("", TObject::kOverwrite); // Zapisz canvas do pliku root

  TCanvas *cDataSubt = new TCanvas("cDataSubt", "Data - MC sum Canvas", 800, 600);
  
  dataWithoutBackground->GetYaxis()->SetRangeUser(0, dataWithoutBackground->GetMaximum() * 1.2);

  dataWithoutBackground->SetLineColor(KLOE::channColor.at("Data"));
  dataWithoutBackground->Draw("PE1");

  histograms1D[HistogramType::CHARGED_INV_MASS]["3pi0"]->SetLineColor(KLOE::channColor.at("3pi0"));
  histograms1D[HistogramType::CHARGED_INV_MASS]["3pi0"]->Draw("HIST SAME");

  cDataSubt->SaveAs((img_path + "data_minus_mc_sum.svg").c_str());
  if (outputFilePtr) cDataSubt->Write("", TObject::kOverwrite); // Zapisz canvas do pliku root

  TCanvas *cCorrDT = new TCanvas("cCorrDT", "Correction Factors Delta T Canvas", 800, 600);
  corrFactorsDT->SetLineColor(KLOE::channColor.at("Data"));
  corrFactorsDT->GetYaxis()->SetRangeUser(0, corrFactorsDT->GetMaximum() * 1.2);
  corrFactorsDT->GetYaxis()->SetTitle("Weight [-]");
  corrFactorsDT->Draw("PE1");
  cCorrDT->SaveAs((img_path + "correction_factors_dt.svg").c_str());
  if (outputFilePtr) cCorrDT->Write("", TObject::kOverwrite);

  TCanvas *cDataSubtDT = new TCanvas("cDataSubtDT", "Data - MC sum Delta T Canvas", 800, 600);
  cDataSubtDT->cd();
  dataWithoutBackgroundDT->SetLineColor(KLOE::channColor.at("Data"));
  dataWithoutBackgroundDT->Draw("PE1");

  histograms1D[HistogramType::DELTA_T_TRILATERATION]["3pi0"]->SetLineColor(KLOE::channColor.at("3pi0"));
  histograms1D[HistogramType::DELTA_T_TRILATERATION]["3pi0"]->Draw("HIST SAME");

  cDataSubtDT->SaveAs((img_path + "data_minus_mc_sum_dt.svg").c_str());
  if (outputFilePtr) cDataSubtDT->Write("", TObject::kOverwrite);

  TCanvas *cCorrChargedTime = new TCanvas("cCorrChargedTime", "Correction Factors Delta T Canvas", 800, 600);
  corrFactorsChargedTime->SetLineColor(KLOE::channColor.at("Data"));
  corrFactorsChargedTime->GetYaxis()->SetRangeUser(0, corrFactorsChargedTime->GetMaximum() * 1.2);
  corrFactorsChargedTime->GetYaxis()->SetTitle("Weight [-]");
  corrFactorsChargedTime->Draw("PE1");
  cCorrChargedTime->SaveAs((img_path + "correction_factors_charged_time.svg").c_str());
  if (outputFilePtr) cCorrChargedTime->Write("", TObject::kOverwrite);

  TCanvas *cDataSubtChargedTime = new TCanvas("cDataSubtChargedTime", "Data - MC sum Charged Time Canvas", 800, 600);
  cDataSubtChargedTime->cd();
  dataWithoutBackgroundChargedTime->SetLineColor(KLOE::channColor.at("Data"));
  dataWithoutBackgroundChargedTime->Draw("PE1");

  histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["3pi0"]->SetLineColor(KLOE::channColor.at("3pi0"));
  histograms1D[HistogramType::TIME_CHARGED_TRILATERATION]["3pi0"]->Draw("HIST SAME");

  cDataSubtChargedTime->SaveAs((img_path + "data_minus_mc_sum_charged_time.svg").c_str());
  if (outputFilePtr) cDataSubtChargedTime->Write("", TObject::kOverwrite);

  // --- Creation of TRatioPlot for the ratio of Data to MC sum
  TCanvas *cRatio = new TCanvas("cRatio", "Data/MC Ratio Canvas", 800, 1000);
  cRatio->SetBottomMargin(0.2); // Adjust bottom margin for ratio plot
  cRatio->SetLeftMargin(0.15);  // Adjust left margin for ratio plot
  
  if (outputFilePtr) outputFilePtr->mkdir("three_pi0/data_mc_ratio");
  if (outputFilePtr) outputFilePtr->cd("three_pi0/data_mc_ratio");

  for (auto const &histType : RatioPlots)
  {
    TH1 *dataHist = histograms1D[histType]["Data"];
    TH1 *mcSumHist = histograms1D[histType]["MC sum"];

    if (!dataHist || !mcSumHist || dataHist->GetEntries() == 0 || mcSumHist->GetEntries() == 0)
      continue;

    if (mcSumHist->Integral(0, mcSumHist->GetNbinsX() + 1) <= 0.0)
      continue;

    cRatio->Clear();
    cRatio->cd();

    dataHist->SetMarkerStyle(20);
    dataHist->SetMarkerSize(0.8);
    dataHist->SetLineColor(KLOE::channColor.at("Data"));

    mcSumHist->SetLineColor(KLOE::channColor.at("MC sum"));
    mcSumHist->SetLineWidth(2);

    TRatioPlot *ratioPlot = new TRatioPlot(dataHist, mcSumHist, "diffsig");
    ratioPlot->SetH1DrawOpt("PE1");
    ratioPlot->SetH2DrawOpt("HIST");
    ratioPlot->SetGraphDrawOpt("PE1");

    ratioPlot->SetSeparationMargin(0.03);
    ratioPlot->SetLeftMargin(0.15);
    ratioPlot->SetRightMargin(0.08);
    ratioPlot->SetUpTopMargin(0.06);
    ratioPlot->SetLowTopMargin(0.02);
    ratioPlot->SetLowBottomMargin(0.4);

    const double yMax = std::max(dataHist->GetMaximum(), mcSumHist->GetMaximum());
    const double yRange = (yMax > 0.0) ? yMax * 1.25 : 1.0;

    ratioPlot->Draw();

    ratioPlot->GetUpperRefYaxis()->SetTitle("Counts");
    ratioPlot->GetUpperRefYaxis()->SetRangeUser(0.0, yRange);
    ratioPlot->GetUpperRefYaxis()->SetTitleOffset(1.1);

    ratioPlot->GetLowerRefYaxis()->SetTitle("(Data-MC)/#sigma");
    ratioPlot->GetLowerRefYaxis()->SetRangeUser(-5.0, 5.0);
    ratioPlot->GetLowerRefYaxis()->SetNdivisions(505);
    ratioPlot->GetLowerRefYaxis()->SetTitleOffset(2.0);
    // ratioPlot->GetLowerRefYaxis()->SetLabelSize(0.08);
    ratioPlot->GetLowerRefYaxis()->SetTitleSize(0.03);

    ratioPlot->GetLowerRefXaxis()->SetTitle(dataHist->GetXaxis()->GetTitle());
    // ratioPlot->GetLowerRefXaxis()->SetTitleSize(0.11);
    // ratioPlot->GetLowerRefXaxis()->SetLabelSize(0.09);
    ratioPlot->GetLowerRefXaxis()->SetTitleOffset(1.1);

    ratioPlot->GetUpperRefXaxis()->SetLabelSize(0.0);

    ratioPlot->GetLowerPad()->SetGridy();
    ratioPlot->GetLowerPad()->SetTicks(1, 1);
    ratioPlot->GetUpperPad()->SetTicks(1, 1);

    cRatio->Modified();
    cRatio->Update();
    cRatio->SaveAs((img_path + HistoRegistry.at(histType).namePrefix + "data_mc_ratio.svg").c_str());
    if (outputFilePtr) cRatio->Write("", TObject::kOverwrite); // Zapisz canvas do pliku root

  }

  for (const auto &num : goodClustersFourKinFitCounts)
  {
    std::cout << "[+] Good clusters (4 gamma kin fit) for mctruth " << chosenMctruthComparison << ": " << num.first << " -> " << num.second << std::endl;
  }

  for (const auto &num : goodClustersSixCounts)
  {
    std::cout << "[+] Good clusters (6 gamma) for mctruth " << chosenMctruthComparison << ": " << num.first << " -> " << num.second << std::endl;
  }

  for (const auto &num : goodClustersTriangleCounts)
  {
    std::cout << "[+] Good clusters (triangle) for mctruth " << chosenMctruthComparison << ": " << num.first << " -> " << num.second << std::endl;
  }

  if (outputFilePtr)
  {
    outputFilePtr->cd();
    outputFilePtr->Write();
    outputFilePtr->Close();
  }

  return 0;
}