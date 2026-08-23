import ROOT

file = ROOT.TFile("/data/ssd/gamrat/python-kloe-analysis/scripts/results/control_sample_corr_factors/control_sample_corr_factors_backup.root", "READ")

if file.IsZombie():
    print("Error opening file.")
    exit()

channels = ["semileptonic", "three_pi0"]
paths = {"/correction_factors/cCorr": "correction_factors", "/correction_factors/cDataSubt": "data_subtracted", "histograms1D/"}

if file.IsOpen():
    print("File opened successfully.")

    for channel in channels:
      for path, name in paths.items():

        full_path = channel + path
        obj = file.Get(full_path)
        if not obj:
            print("Object NOT found at path: " + full_path)
            continue

        obj.SetWindowSize(1200, 1200)

        primitives = obj.GetListOfPrimitives()
        if channel == "semileptonic" and name == "correction_factors":
          primitives.FindObject(name).SetTitle("Correction Factors for K_{S}K_{L}#rightarrow#pi^{0}#pi^{0}#pi^{#pm}l^{#mp}#nu")
          primitives.FindObject(name).GetYaxis().SetRangeUser(0.0, 1.4)

        if channel == "three_pi0":
          if name == "correction_factors":
            primitives.FindObject(name).SetTitle("Correction Factors for K_{S}K_{L}#rightarrow3#pi^{0}#pi^{+}#pi^{-}")
            primitives.FindObject(name).GetXaxis().SetTitle("m^{inv}_{+-} [MeV/c^{2}]")
          else:
            primitives.FindObject("data_without_background").GetXaxis().SetTitle("m^{inv}_{+-} [MeV/c^{2}]")
        

        obj.Draw()

        obj.Modified()
        obj.Update()

        figname = "{name}_{channel}.svg"
        obj.Print(figname.format(name=name, channel=channel))
    file.Close()





