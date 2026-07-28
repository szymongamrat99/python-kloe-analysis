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
     {"h_bestErrorSixGamma_", "Best Error of Six Gamma Fit;#sigma_{6#gamma} [cm^{2}];Counts", 100, 0.0, 3000.0}},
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
  // gErrorIgnoreLevel = kSysError;
  KLOE::setGlobalStyle();
  gStyle->SetOptStat(0);

  KLOE::BRCorrectionFactors corr_factors_br;

  ErrorHandling::ErrorLogs logger("logs/");
  Utils::InitializeVariables(logger);
  KLOE::interference interf;

  TChain *chain = new TChain("h1");
  KloeTools::LoadHypothesisChains(chain, host, hypothesis, 10);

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

  TTreeReaderValue<double> Chi2SignalKinFit(reader, "Chi2SignalKinFit");
  TTreeReaderValue<double> bestErrorSixGamma(reader, "bestErrorSixGamma");

  TTreeReaderValue<int> other_flag(reader, "otherFlag");
  TTreeReaderValue<int> isr_flag(reader, "isrFlag");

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

  std::map<int, int> other_num;
  int other_total = 0;

  while (reader.Next())
  {
    bool isEvent = chosenMctruthComparison == *mctruth;

    if (!isEvent)
    {
      continue;
    }

    double R_neutral = sqrt(pow(Knerec[6], 2) + pow(Knerec[7], 2) + pow(Knerec[8], 2));
    double R_charged = sqrt(pow(Kchrec[6], 2) + pow(Kchrec[7], 2) + pow(Kchrec[8], 2));

    std::string channel = (std::string)KLOE::otherChannName.at(*other_flag);

    other_num[*other_flag]++;
    other_total++;

    double delta_t_fit = *time_ch_CM_signal_fit - *time_ne_CM_signal_fit;

    if (1)
    {
      histograms1D[HistogramType::NEUTRAL_SIX_GAMMA_INV_MASS][channel]->Fill(KnerecSix[5]);
      histograms1D[HistogramType::NEUTRAL_FOUR_GAMMA_INV_MASS][channel]->Fill(Knerec[5]);
      histograms1D[HistogramType::CHARGED_INV_MASS][channel]->Fill(Kchrec[5]);

      histograms1D[HistogramType::DELTA_T_FIT][channel]->Fill(delta_t_fit);

      histograms1D[HistogramType::CHI2_SIGNAL_KIN_FIT][channel]->Fill(*Chi2SignalKinFit);
      histograms1D[HistogramType::BEST_ERROR_SIX_GAMMA][channel]->Fill(*bestErrorSixGamma);

      histograms1D[HistogramType::R_CHARGED][channel]->Fill(R_charged);
      histograms1D[HistogramType::R_NEUTRAL][channel]->Fill(R_neutral);
    }

  }

  std::cout << "[+] Total events processed: " << other_total << std::endl;
  for (const auto &entry : other_num)
  {
    std::cout << "[+] " << KLOE::otherChannTitle.at(KLOE::otherChannName.at(entry.first)) << ": " << entry.second << " events (" << (static_cast<double>(entry.second) / other_total) * 100 << "%)" << std::endl;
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

  return 0;
}