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
#include <GeneratedVariables.h>

enum class HistogramType
{
  NEUTRAL_SIX_GAMMA_INV_MASS,
  ENERGY_SIX_GAMMA,
  NEUTRAL_FOUR_GAMMA_INV_MASS,
  ENERGY_FOUR_GAMMA,
  CHARGED_INV_MASS,
  CHI2_SIGNAL_KIN_FIT,
  DELTA_T_FIT,
  BEST_ERROR_SIX_GAMMA,
  R_CHARGED,
  R_NEUTRAL,
  UNKNOWN
};

enum class HistogramType2D
{
  DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS,
  ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA,
  NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL,
  NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL,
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
    HistogramType::BEST_ERROR_SIX_GAMMA,
    HistogramType::R_CHARGED,
    HistogramType::R_NEUTRAL};

const std::vector<HistogramType> RatioPlots = {
    HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS,
    HistogramType::ENERGY_FOUR_GAMMA,
    HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS,
    HistogramType::ENERGY_SIX_GAMMA};

const std::vector<std::pair<HistogramType, int>> HistogramTypesComparison = {
    {HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS, 6},
    {HistogramType::ENERGY_SIX_GAMMA, 4},
    {HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS, 4},
    {HistogramType::ENERGY_FOUR_GAMMA, 4},
    {HistogramType::CHARGED_INV_MASS, 4},
    {HistogramType::CHI2_SIGNAL_KIN_FIT, 0},
    {HistogramType::DELTA_T_FIT, 0},
    {HistogramType::BEST_ERROR_SIX_GAMMA, 6},
    {HistogramType::R_CHARGED, 0},
    {HistogramType::R_NEUTRAL, 0}};

const std::vector<HistogramType2D> AllHistogramTypes2D = {
    HistogramType2D::DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS,
    HistogramType2D::ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA,
    HistogramType2D::NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL,
    HistogramType2D::NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL};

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
     {"h_invMassNeutralSix_", "Invariant Mass of Neutral Kaon (6 gammas);m^{inv}_{6#gamma} [MeV/c^{2}];Counts", 100, 100.0, 1000.0}},
    {HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS,
     {"h_invMassNeutralFour_", "Invariant Mass of Neutral Kaon (4 gammas);m^{inv}_{4#gamma} [MeV/c^{2}];Counts", 100, 0.0, 1000.0}},
    {HistogramType::CHARGED_INV_MASS,
     {"h_invMassCharged_", "Invariant Mass of Charged Kaon;m^{inv}_{K_{+-}} [MeV/c^{2}];Counts", 100, 300.0, 600.0}},
    {HistogramType::CHI2_SIGNAL_KIN_FIT,
     {"h_chi2SignalKinFit_", "Chi2 of Signal Kinematic Fit;#chi^{2};Counts", 100, 0.0, 100.0}},
    {HistogramType::DELTA_T_FIT,
     {"h_deltaTFit_", "Time difference t_{ch} - t_{ne};#Deltat [#tau_{S}];Counts", 100, -300.0, 300.0}},
    {HistogramType::BEST_ERROR_SIX_GAMMA,
     {"h_bestErrorSixGamma_", "Best Error of Six Gamma Fit;#sigma_{6#gamma} [cm];Counts", 100, 0.0, 3000.0}},
    {HistogramType::ENERGY_SIX_GAMMA,
     {"h_energySixGamma_", "Energy of Six Gamma System;E_{6#gamma} [MeV];Counts", 100, 0.0, 1000.0}},
    {HistogramType::ENERGY_FOUR_GAMMA,
     {"h_energyFourGamma_", "Energy of Four Gamma System;E_{4#gamma} [MeV];Counts", 100, 0.0, 1000.0}},
    {HistogramType::R_CHARGED,
     {"h_rCharged_", "R_{charged};R_{charged} [cm];Counts", 100, 0.0, 300.0}},
    {HistogramType::R_NEUTRAL,
     {"h_rNeutral_", "R_{neutral};R_{neutral} [cm];Counts", 100, 0.0, 300.0}}};

const std::map<HistogramType2D, HistoConfig2D> HistoRegistry2D = {
    {HistogramType2D::DELTA_T_FIT_VS_NEUTRAL_FOUR_GAMMA_INV_MASS,
     {"h_deltaTFit_vs_invMassNeutralFour_", "Time difference t_{ch} - t_{ne} vs Invariant Mass of Neutral Kaon (4 gammas);#Deltat [#tau_{S}];m^{inv}_{4#gamma} [MeV/c^{2}]", 100, -300.0, 50.0, 100, 300.0, 600.0}},
    {HistogramType2D::ENERGY_SIX_GAMMA_VS_ENERGY_FOUR_GAMMA,
     {"h_energySixGamma_vs_energyFourGamma_", "Energy of Six Gamma System vs Energy of Four Gamma System;E_{4#gamma} [MeV];E_{6#gamma} [MeV]", 100, 200.0, 800.0, 100, 200.0, 800.0}},
    {HistogramType2D::NEUTRAL_SIX_GAMMA_INV_MASS_VS_R_NEUTRAL,
     {"h_invMassNeutralSix_vs_rNeutral_", "Invariant Mass of Neutral Kaon (6 gammas) vs R_{neutral};R_{neutral} [cm];m^{inv}_{6#gamma} [MeV/c^{2}]", 100, 0.0, 300.0, 100, 0.0, 1000.0}},
    {HistogramType2D::NEUTRAL_FOUR_GAMMA_INV_MASS_VS_R_NEUTRAL,
     {"h_invMassNeutralFour_vs_rNeutral_", "Invariant Mass of Neutral Kaon (4 gammas) vs R_{neutral};R_{neutral} [cm];m^{inv}_{4#gamma} [MeV/c^{2}]", 100, 0.0, 300.0, 100, 0.0, 1000.0}}};

int other_channel_check(const std::string &host, const std::string &hypothesis)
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
  KloeTools::LoadHypothesisChains(chain, host, hypothesis, 1);

  TTreeReader reader(chain);

  std::string img_path = "img/other_flags/";

  std::cout << "[+] Total entries in chain: " << reader.GetEntries(true) << std::endl;

  TTreeReaderValue<int> mcflag(reader, "mcflag");
  TTreeReaderValue<int> mctruth(reader, "mctruth");
  TTreeReaderValue<int> nvtxmc(reader, "nvtxmc");
  TTreeReaderValue<int> ntmc(reader, "ntmc");

  TTreeReaderArray<int> pidmc(reader, "pidmc");
  TTreeReaderArray<int> mother(reader, "mother");
  TTreeReaderArray<int> vtxmc(reader, "vtxmc");

  TTreeReaderValue<double> time_ch_CM_signal_fit(reader, "KaonChTimeCMSignalFit");
  TTreeReaderValue<double> time_ne_CM_signal_fit(reader, "KaonNeTimeCMSignalFit");

  TTreeReaderArray<double> KnerecSix(reader, "KnerecSix");
  TTreeReaderArray<double> Knerec(reader, "Knerec");
  TTreeReaderArray<double> KnerecTriangle(reader, "KnerecTriangle");
  TTreeReaderArray<double> KnerecFit(reader, "KnerecFit");

  TTreeReaderArray<double> Kchrec(reader, "Kchrec");

  reader.SetEntry(0);

  // TH1 defs
  // inv masses
  std::map<HistogramType, std::map<std::string, TH1 *>> histograms1D;
  std::map<HistogramType, std::unordered_map<int, TH1 *>> histogramsComparison;
  std::map<HistogramType2D, std::map<std::string, TH2 *>> histograms2D;

  for (const auto &histType : AllHistogramTypes)
    for (const auto &ch : KLOE::otherChannName)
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
    for (const auto &ch : KLOE::otherChannName)
    {
      std::string channName_str = (std::string)ch.second;
      const auto &config = HistoRegistry2D.at(histType2D);
      histograms2D[histType2D][channName_str] = new TH2F((config.namePrefix + channName_str).c_str(), config.titlePrefix.c_str(),
                                                         config.xBins, config.xMin, config.xMax,
                                                         config.yBins, config.yMin, config.yMax);
    }

  std::cout << "[+] Starting event loop..." << std::endl;

  int chosenMctruthComparison = 6;

  TFile *outputFile = new TFile("results/detailed_other_flags/flags.root", "RECREATE");
  TTree *outputTree = new TTree("flags", "Flags for other");

  std::map<int, int> other_num;
  int other_total = 0;

  while (reader.Next())
  {
    bool isEvent = chosenMctruthComparison == *mctruth;

    if (!isEvent)
      continue;

    int other_flag = 0;
    int isr_flag = 0;

    int Kl = 0, Ks = 0, Kplus = 0, Kminus = 0, pi0phi = 0, piplusphi = 0, piminusphi = 0, gammaphi = 0, otherphi = 0;
    int Ksregen = 0, pi0kl = 0, pipluskl = 0, piminuskl = 0, muonpluskl = 0, muonminuskl = 0, positronkl = 0, electronkl = 0;
    int pi0ks = 0, piplusks = 0, piminusks = 0, muonplusks = 0, muonminusks = 0, positronks = 0, electronks = 0;
    int pi0kplus = 0, pipluskplus = 0, piminuskplus = 0, muonpluskplus = 0, muonminuskplus = 0, positronkplus = 0, electronkplus = 0;
    int pi0kminus = 0, pipluskminus = 0, piminuskminus = 0, muonpluskminus = 0, muonminuskminus = 0, positronkminus = 0, electronkminus = 0;
    int otherkl = 0, otherks = 0, otherkplus = 0, otherkminus = 0;
    int Kllambda = 0, Kslambda = 0, Ksgamma = 0, Klgamma = 0;
    int Kplusgamma = 0, Kminusgamma = 0;

    for (Int_t j = 0; j < *ntmc; ++j)
    {
      if (mother[vtxmc[j] - 1] == 50)
      {
        switch (pidmc[j])
        {
        case 10:
          Kl++;
          break;
        case 16:
          Ks++;
          break;
        case 11:
          Kplus++;
          break;
        case 12:
          Kminus++;
          break;
        case 7:
          pi0phi++;
          break;
        case 8:
          piplusphi++;
          break;
        case 9:
          piminusphi++;
          break;
        case 1:
          gammaphi++;
          break;
        default:
          otherphi++;
          break;
        }
      }
      else if (mother[vtxmc[j] - 1] == 10)
      {
        switch (pidmc[j])
        {
        case 16:
          Ksregen++;
          break;
        case 7:
          pi0kl++;
          break;
        case 8:
          pipluskl++;
          break;
        case 9:
          piminuskl++;
          break;
        case 5:
          muonpluskl++;
          break;
        case 6:
          muonminuskl++;
          break;
        case 2:
          positronkl++;
          break;
        case 3:
          electronkl++;
          break;
        case 18:
          Kllambda++;
          break;
        case 1:
          Klgamma++;
          break;
        default:
        {
          otherkl++;
          break;
        }
        }
      }
      else if (mother[vtxmc[j] - 1] == 16)
      {
        switch (pidmc[j])
        {
        case 7:
          pi0ks++;
          break;
        case 8:
          piplusks++;
          break;
        case 9:
          piminusks++;
          break;
        case 5:
          muonplusks++;
          break;
        case 6:
          muonminusks++;
          break;
        case 2:
          positronks++;
          break;
        case 3:
          electronks++;
          break;
        case 18:
          Kslambda++;
          break;
        case 1:
          Ksgamma++;
          break;
        default:
        {
          otherks++;
          break;
        }
        }
      }
      else if (mother[vtxmc[j] - 1] == 11)
      {
        switch (pidmc[j])
        {
        case 7:
          pi0kplus++;
          break;
        case 8:
          pipluskplus++;
          break;
        case 9:
          piminuskplus++;
          break;
        case 5:
          muonpluskplus++;
          break;
        case 6:
          muonminuskplus++;
          break;
        case 2:
          positronkplus++;
          break;
        case 3:
          electronkplus++;
          break;
        case 1:
          Kplusgamma++;
          break;
        default:
        {
          otherkplus++;
          break;
        }
        }
      }
      else if (mother[vtxmc[j] - 1] == 12)
      {
        switch (pidmc[j])
        {
        case 7:
          pi0kminus++;
          break;
        case 8:
          pipluskminus++;
          break;
        case 9:
          piminuskminus++;
          break;
        case 5:
          muonpluskminus++;
          break;
        case 6:
          muonminuskminus++;
          break;
        case 2:
          positronkminus++;
          break;
        case 3:
          electronkminus++;
          break;
        case 1:
          Kminusgamma++;
          break;
        default:
        {
          otherkminus++;
          break;
        }
        }
      }
    }

    Bool_t base_kplusminus = (pi0phi == 0 && piplusphi == 0 && piminusphi == 0 && otherphi == 0 && otherks == 0 && otherkl == 0 &&
                              Ksregen == 0 && Kplus == 1 && Kminus == 1);

    Bool_t base_ksl = (pi0phi == 0 && piplusphi == 0 && piminusphi == 0 && otherphi == 0 &&
                       Ksregen == 0 && Kl == 1 && Ks == 1);

    Bool_t kplusminus_pipluspi0_piminuspi0 = base_kplusminus && (pi0kplus == 1 && pipluskplus == 1 && pi0kminus == 1 && piminuskminus == 1);

    Bool_t kplusminus_muplus_muminus = base_kplusminus && (muonpluskplus == 1 && muonminuskminus == 1);

    Bool_t kplusminus_pipluspi0_muminus = base_kplusminus && (pi0kplus == 1 && pipluskplus == 1 && muonminuskminus == 1);

    Bool_t kplusminus_pipluspi0pi0_muminus = base_kplusminus && (pi0kplus == 2 && pipluskplus == 1 && muonminuskminus == 1);

    Bool_t kplusminus_pipluspi0pi0_piminuspi0pi0 = base_kplusminus && (pi0kplus == 2 && pipluskplus == 1 && pi0kminus == 2 && piminuskminus == 1);

    Bool_t kplusminus_mupluspi0_piminuspi0pi0 = base_kplusminus && (muonpluskplus == 1 && pi0kplus == 1 && pi0kminus == 2 && piminuskminus == 1);

    Bool_t kplusminus_pipluspi0_piminuspi0pi0 = base_kplusminus && (pi0kplus == 1 && pipluskplus == 1 && pi0kminus == 2 && piminuskminus == 1);

    Bool_t kplusminus_pipluspi0pi0_piminuspi0 = base_kplusminus && (pi0kplus == 2 && pipluskplus == 1 && pi0kminus == 1 && piminuskminus == 1);

    Bool_t kplusminus_muplus_piminuspi0 = base_kplusminus && (muonpluskplus == 1 && pi0kminus == 1 && piminuskminus == 1);

    Bool_t kplusminus_muplus_piminuspi0pi0 = base_kplusminus && (muonpluskplus == 1 && pi0kminus == 2 && piminuskminus == 1);

    Bool_t kplusminus_positron_piminuspi0 = base_kplusminus && (positronkplus == 1 && pi0kminus == 1 && piminuskminus == 1);
    
    Bool_t kplusminus_pi0pi0piplus_pi0electronpositron = base_kplusminus && ((pipluskplus == 1 && pi0kplus == 2 && pi0kminus == 1 && electronkminus == 1) || (piminuskminus == 1 && pi0kminus == 2 && pi0kplus == 1 && positronkplus == 1) || (pipluskplus == 1 && pi0kplus == 2 && pi0kminus == 1 && muonminuskminus == 1) || (piminuskminus == 1 && pi0kminus == 2 && pi0kplus == 1 && muonpluskplus == 1));

    Bool_t kplusminus_pi0piplus_pi0electronpositron = base_kplusminus && ((pipluskplus == 1 && pi0kplus == 1 && pi0kminus == 1 && electronkminus == 1) || (piminuskminus == 1 && pi0kminus == 1 && pi0kplus == 1 && positronkplus == 1) || (pipluskplus == 1 && pi0kplus == 1 && pi0kminus == 1 && muonminuskminus == 1) || (piminuskminus == 1 && pi0kminus == 1 && pi0kplus == 1 && muonpluskplus == 1));

    Bool_t ksl_3pi0_pipluspiminusgamma = base_ksl && ((pi0kl == 3 && piplusks == 1 && piminusks == 1 && Ksgamma == 1) || (pi0ks == 3 && pipluskl == 1 && piminuskl == 1 && Klgamma == 1));

    Bool_t ksl_3pi0_semileptonic = base_ksl && ((pi0kl == 3 && positronks == 1 && piminusks == 1) || (pi0kl == 3 && electronks == 1 && piplusks == 1) || (pi0ks == 3 && positronkl == 1 && piminuskl == 1) || (pi0ks == 3 && electronkl == 1 && pipluskl == 1) || (pi0kl == 3 && muonplusks == 1 && piminusks == 1) || (pi0kl == 3 && muonminusks == 1 && piplusks == 1) || (pi0ks == 3 && muonpluskl == 1 && piminuskl == 1) || (pi0ks == 3 && muonminuskl == 1 && pipluskl == 1));

    Bool_t ksl_3pi0_2pi0 = base_ksl && ((pi0kl == 3 && pi0ks == 2) || (pi0ks == 3 && pi0kl == 2));

    Bool_t ksl_pipluspiminuspi0 = base_ksl && ((pipluskl == 1 && piminuskl == 1 && pi0kl == 1) || (piplusks == 1 && piminusks == 1 && pi0ks == 1));

    Bool_t ksl_lambda = base_ksl && (Kllambda == 1 || Kslambda == 1);

    Bool_t ksl_pi0pi0pielectron = base_ksl && ((pi0ks == 2 && piminuskl == 1 && positronkl == 1) || (pi0ks == 2 && pipluskl == 1 && electronkl == 1));

    Bool_t omegapi0_pipluspiminuspi0 = (pi0phi == 1 && piplusphi == 1 && piminusphi == 1 && otherphi == 0);

    Bool_t ksl_semileptonic_muon = base_ksl && ((muonpluskl == 1 && piminuskl == 1 && pi0ks == 2) || (muonminuskl == 1 && pipluskl == 1 && pi0ks == 2) || (muonplusks == 1 && piminusks == 1 && pi0kl == 2) || (muonminusks == 1 && piplusks == 1 && pi0kl == 2));

    Bool_t ksl_semileptonic_electron = base_ksl && ((positronkl == 1 && piminuskl == 1 && pi0ks == 2) || (electronkl == 1 && pipluskl == 1 && pi0ks == 2) || (positronks == 1 && piminusks == 1 && pi0kl == 2) || (electronks == 1 && piplusks == 1 && pi0kl == 2));

    if (gammaphi > 0)
    {
      isr_flag = 1;
    }

    if (!kplusminus_pipluspi0_piminuspi0 && !kplusminus_muplus_muminus && !kplusminus_pipluspi0_muminus && !kplusminus_muplus_piminuspi0 && !ksl_3pi0_pipluspiminusgamma && !ksl_pipluspiminuspi0 && !ksl_lambda && !kplusminus_pipluspi0pi0_piminuspi0pi0 && !kplusminus_pipluspi0_piminuspi0pi0 && !kplusminus_pipluspi0pi0_piminuspi0 && !ksl_pi0pi0pielectron && !kplusminus_positron_piminuspi0 && !kplusminus_mupluspi0_piminuspi0pi0 && !omegapi0_pipluspiminuspi0 && !ksl_semileptonic_muon && !ksl_semileptonic_electron && !kplusminus_muplus_piminuspi0pi0 && !kplusminus_pipluspi0pi0_muminus && !ksl_3pi0_semileptonic && !ksl_3pi0_2pi0 && !kplusminus_pi0pi0piplus_pi0electronpositron && !kplusminus_pi0piplus_pi0electronpositron)
    {
      other_flag = 22;

      std::cout << "[!] Unrecognized event with mctruth = " << *mctruth << " and mcflag = " << *mcflag << std::endl;
        std::cout << "    Kl: " << Kl << ", Ks: " << Ks << ", Kplus: " << Kplus << ", Kminus: " << Kminus << std::endl;
        std::cout << "    pi0phi: " << pi0phi << ", piplusphi: " << piplusphi << ", piminusphi: " << piminusphi << ", gammaphi: " << gammaphi << ", otherphi: " << otherphi << std::endl;
        std::cout << "    pi0kl: " << pi0kl << ", pipluskl: " << pipluskl << ", piminuskl: " << piminuskl << ", muonpluskl: " << muonpluskl << ", muonminuskl: " << muonminuskl << std::endl;
        std::cout << "    pi0ks: " << pi0ks << ", piplusks: " << piplusks << ", piminusks: " << piminusks << ", muonplusks: " << muonplusks << ", muonminusks: " << muonminusks << std::endl;
        std::cout << "    pi0kplus: " << pi0kplus << ", pipluskplus: " << pipluskplus << ", piminuskplus: " << piminuskplus << ", muonpluskplus: " << muonpluskplus << ", muonminuskplus: " << muonminuskplus << std::endl;
        std::cout << "    pi0kminus: " << pi0kminus << ", pipluskminus: " << pipluskminus << ", piminuskminus: " << piminuskminus << ", muonpluskminus: " << muonpluskminus << ", muonminuskminus: " << muonminuskminus << std::endl;
        std::cout << "    Kllambda: " << Kllambda << ", Kslambda: " << Kslambda << ", Ksgamma: " << Ksgamma << ", Klgamma: " << Klgamma << std::endl;
        std::cout << "    Kplusgamma: " << Kplusgamma << ", Kminusgamma: " << Kminusgamma << std::endl;
        std::cout << "    otherkl: " << otherkl << ", otherks: " << otherks << ", otherkplus: " << otherkplus << ", otherkminus: " << otherkminus << std::endl;
        std::cout << "    Ksregen: " << Ksregen << std::endl;
        std::cout << "   electronkl: " << electronkl << ", positronkl: " << positronkl << ", electronks: " << electronks << ", positronks: " << positronks << std::endl;
        std::cout << "   electronkplus: " << electronkplus << ", positronkplus: " << positronkplus << ", electronkminus: " << electronkminus << ", positronkminus: " << positronkminus << std::endl;

        std::cout << "-----------------------------------------" << std::endl;
    }
    else
    {
      if (kplusminus_pipluspi0_piminuspi0)
        other_flag = 1;
      else if (kplusminus_muplus_muminus)
        other_flag = 2;
      else if (kplusminus_pipluspi0_muminus)
        other_flag = 3;
      else if (kplusminus_muplus_piminuspi0)
        other_flag = 4;
      else if (ksl_3pi0_pipluspiminusgamma)
      {
        other_flag = 5;
      }
      else if (ksl_pipluspiminuspi0)
        other_flag = 6;
      else if (ksl_lambda)
        other_flag = 7;
      else if (kplusminus_pipluspi0pi0_piminuspi0pi0)
        other_flag = 8;
      else if (kplusminus_pipluspi0_piminuspi0pi0)
        other_flag = 9;
      else if (kplusminus_pipluspi0pi0_piminuspi0)
        other_flag = 10;
      else if (ksl_pi0pi0pielectron)
        other_flag = 11;
      else if (kplusminus_positron_piminuspi0)
        other_flag = 12;
      else if (kplusminus_mupluspi0_piminuspi0pi0)
        other_flag = 13;
      else if (omegapi0_pipluspiminuspi0)
        other_flag = 14;
      else if (ksl_semileptonic_muon)
        other_flag = 15;
      else if (kplusminus_muplus_piminuspi0pi0)
        other_flag = 16;
      else if (kplusminus_pipluspi0pi0_muminus)
        other_flag = 17;
      else if (ksl_3pi0_semileptonic)
        other_flag = 18;
      else if (ksl_3pi0_2pi0)
        other_flag = 19;
      else if (kplusminus_pi0pi0piplus_pi0electronpositron)
        other_flag = 20;
      else if (kplusminus_pi0piplus_pi0electronpositron)
        other_flag = 21;
    }

    std::string channel = (std::string)KLOE::otherChannName.at(other_flag);

    other_num[other_flag]++;
    other_total++;

    double delta_t_fit = *time_ch_CM_signal_fit - *time_ne_CM_signal_fit;

    if (1)
    {
      histograms1D[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][channel]->Fill(KnerecSix[5]);
      histograms1D[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][channel]->Fill(Knerec[5]);
      histograms1D[HistogramType::CHARGED_INV_MASS][channel]->Fill(Kchrec[5]);

      histograms1D[HistogramType::DELTA_T_FIT][channel]->Fill(delta_t_fit);
    }
  }

  std::cout << "[+] Total events processed: " << other_total << std::endl;
  for (const auto &entry : other_num)
  {
    std::cout << "[+] Other flag " << entry.first << ": " << entry.second << " events (" << (static_cast<double>(entry.second) / other_total) * 100 << "%)" << std::endl;
  }

  // ─── Rysowanie histogramów i zapisywanie do plików ─────────────────────────────

  for (const auto &histType : AllHistogramTypes)
  {
    const auto &config = HistoRegistry.at(histType);

    // 1. Zbierz wszystkie histogramy dla danego typu do wektora par {nazwa_kanału, wskaźnik_na_histogram}
    std::vector<std::pair<std::string, TH1 *>> sortedHistos;
    for (const auto &ch : KLOE::otherChannName)
    {
      std::string channName_str = (std::string)ch.second;

      histograms1D[histType][channName_str]->SetLineColor(KLOE::otherChannColor.at(channName_str));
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
        legend->AddEntry(histo, KLOE::otherChannTitle.at(channName_str), "lep");
      else
        legend->AddEntry(histo, KLOE::otherChannTitle.at(channName_str), "l");
    }

    legend->Draw();
    c->SaveAs((img_path + config.namePrefix + "canvas.svg").c_str());

    legend->Clear();
  }

  outputTree->Write();
  outputFile->Close();

  return 0;
}