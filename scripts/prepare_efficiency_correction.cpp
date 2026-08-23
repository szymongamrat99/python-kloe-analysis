#include <string>
#include <iostream>

#include <TFile.h>
#include <TLegend.h>
#include <TCanvas.h>
#include <TH1.h>


int prepare_efficiency_correction()
{
  // Open input file
  std::string inputFile = "results/control_sample_corr_factors/control_sample_corr_factors.root";
  TFile *inputFilePtr = TFile::Open(inputFile.c_str(), "READ");
  if (inputFilePtr->IsZombie())
  {
    std::cerr << "[-] Failed to open input file: " << inputFile << std::endl;
    return -1;
  }

  // Open output file
  std::string outputFile = "results/control_sample_corr_factors/combined_signal_correction_factors.root";
  TFile *outputFilePtr = TFile::Open(outputFile.c_str(), "RECREATE");
  if (outputFilePtr->IsZombie())
  {
    std::cerr << "[-] Failed to open output file: " << outputFile << std::endl;
    return -1;
  }

  // // Load histograms from input file
  TCanvas *cHistThree = (TCanvas*)inputFilePtr->Get("three_pi0/correction_factors/cDataSubtDT");

  TH1 
    *hThreeMC, 
    *hThreeData;

  if (cHistThree)
  {
    hThreeMC = (TH1*)cHistThree->FindObject("h_deltaTTrilateration_3pi0")->Clone("h_deltaTTrilateration_3pi0_mc");
    hThreeData = (TH1*)cHistThree->FindObject("data_without_background_dt")->Clone("h_deltaTTrilateration_3pi0_data");
  }

  TCanvas *cHistSemi = (TCanvas*)inputFilePtr->Get("semileptonic/correction_factors/cDataSubtDT");

  TH1 
    *hSemiMC, 
    *hSemiData;

  if (cHistSemi)
  {
    hSemiMC = (TH1*)cHistSemi->FindObject("h_deltaTTrilateration_Semileptonic")->Clone("h_deltaTTrilateration_Semi_mc");
    hSemiData = (TH1*)cHistSemi->FindObject("data_without_background_dt")->Clone("h_deltaTTrilateration_Semi_data");
  }

  TCanvas *cHistDoublePi = (TCanvas*)inputFilePtr->Get("doublepi/correction_factors/cDataSubtDT");

  TH1 
    *hDoublePiMC, 
    *hDoublePiData;

  if (cHistDoublePi)
  {
    hDoublePiMC = (TH1*)cHistDoublePi->FindObject("h_deltaTTrilateration_pi+pi-pi+pi-")->Clone("h_deltaTTrilateration_DoublePi_mc");
    hDoublePiData = (TH1*)cHistDoublePi->FindObject("data_without_background_dt")->Clone("h_deltaTTrilateration_DoublePi_data");
  }

  // Add the respective histograms
  TH1 
    *MCSumDt = (TH1*)hThreeMC->Clone("MCSumDt"),
    *DataSumDt = (TH1*)hThreeData->Clone("DataSumDt"),
    *CombinedCorrFactor = (TH1*)hThreeData->Clone("CombinedCorrFactor");

  MCSumDt->Add(hThreeMC, hSemiMC);
  MCSumDt->Add(hDoublePiMC);

  DataSumDt->Add(hThreeData, hSemiData);
  DataSumDt->Add(hDoublePiData);

  CombinedCorrFactor->Divide(DataSumDt, MCSumDt);

  // Draw histograms
  // Raw
  TCanvas *cRaw = new TCanvas("cRaw", "", 1500, 1500);
  MCSumDt->SetLineColor(kRed);
  DataSumDt->SetLineColor(kBlack);
  DataSumDt->SetMarkerStyle(20);

  MCSumDt->Draw("HIST");
  DataSumDt->Draw("PE1 SAME");

  cRaw->SaveAs("raw.svg");
  cRaw->Write("raw");

  // Corr factors
  TCanvas *cCorrFactors = new TCanvas("cCorrFactors", "", 1500, 1500);
  CombinedCorrFactor->SetLineColor(kBlack);
  CombinedCorrFactor->SetMarkerStyle(20);

  CombinedCorrFactor->Draw("PE1");

  cCorrFactors->SaveAs("CorrFactors.svg");
  cCorrFactors->Write("CorrFactors");

  inputFilePtr->Delete();

  outputFilePtr->Write();
  outputFilePtr->Delete();

  return 0;
}