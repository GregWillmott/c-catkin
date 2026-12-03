// GW 2024
// C++17
/*
bin_dfma_200Hg
FMA (DSSD in FMA DAQ) part of the sort code of ANL experiment 1977 (CoulEx of 200,202Hg)
Main stages: (ctrl+f for these)
    (1) Setup (header has histo declarations)
    (2) Kinematics
    (3) exit_dfma (fill, write, close trees)
    (4) sup_dfma
        (4.1) Declarations (inc. mkTH2F() function)
        (4.2) Trees/branches setup
        (4.3) Histo initialisation
        (4.4) Ring/sect traces subfolders and TH2F's
        (4.5) Read map files (dssd_ring_calib_1977_Henderson.map)
        (4.6) Cuts
        (4.7) load_ranges()
    (5) Firmware
        (5.1) Declarations
        (5.2) Handle bytes
        (5.3) Extract IDs, wheel
        (5.4) Pre, post rise sum, rawE -> ehi (digitiser energy)
        (5.5) Extract LED Time Stamp
        (5.6) Extract trace, TS, baseline
        (5.7) Populate DFMAEvent
    (6) bin_dfma
        (6.1) Declarations
        (6.2) Loop through the coincidence events and fish out GEB_TYPE_DFMA data
        (6.3) Look at Time Stamp and event #
        (6.4) Traces
        (6.5) S3HITS struct population
        (6.6) Histogram filling
        (6.7) Print statements
*/
// (1) Setup
#include <stdlib.h>
#include <stdio.h>
#include <stddef.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include <vector>

#include "Rtypes.h"
#include "TROOT.h"
#include "TFile.h"
#include "TRandom.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TObjArray.h"
#include "TObject.h"

#include "TKey.h"
#include "TSystem.h"
#include "TCutG.h"
#include "TTree.h"
#include "gdecomp.h"
#include "limits.h"
#include "TMath.h"
#include "TDirectory.h"
#include "TVector3.h"

#include "GEBSort.h"
#include "GTMerge.h"
#include "functions_dfma.h"
#include "get_dead_layer_corrections2.cpp"
#include "gsang.h"

// -------------------------------------------------------
// Header to store some declarations to make this tidier.
// Has the histo declarations.
#include "bin_dfma_200Hg.hh"
// -------------------------------------------------------

//#define LEFT 1
//#define RIGHT 2
//#define ICDE 4
//#define PPACDE2 5

// (2) Kinematics
// Moved to header as they were all functions


// (3) exit_dfma
int exit_dfma (){
    int i, j;

    for (i = 1; i < 161; i++){
        for (j = 1; j < 161; j++){

            if (dssd_corr[i][j].status > 1){
              chain = dssd_corr[i][j].chain;
              tree->Fill ();
            }

        }
    }

#if(1)
    treef->cd ();

    tree->Write ("tree");
    Pars.f1->cd ();
    treef->Close ();
#endif
//if (trf==NULL) (printf("TRACE FILE DOES NOT CLOSE\n")); 
//fclose(trf); 
}

// (4) sup_dfma
int sup_dfma (){
    #if(1)
    // (4.1) Declarations
    char str1[STRLEN], str2[STRLEN];
    float pi;
    int i, j;

    // From ROOT
    TH1D *mkTH1D (char *, char *, int, double, double);
    TH2F *mkTH2F (char *, char *, int, double, double, int, double, double); // name, title, nbinsX, min, max, nbinsY, min, max
    TH3F *mkTH3F (char *, char *, int, double, double, int, double, double, int, double, double);

    char presortFile[100];
    char compstr[10];
    char onechar[10];

    t_first = 0;
    t_firstge = 0;
    t_last = 0;
    CurSubEvNo = 0;

    // --------------------------
    // (4.2) Trees/branches setup
    // --------------------------
    strcpy (compstr, "2");
    strcpy (presortFile, "TREE_FILES/new_presort.");

    i = strlen (Pars.ROOTFile);

    while (Pars.ROOTFile[i] != '/'){
        i--;
    }

    for (j = i + 1; j < strlen (Pars.ROOTFile); j++){
        onechar[0] = Pars.ROOTFile[j];
        onechar[1] = '\0';
        strcat (presortFile, onechar);
    }
    printf ("ROOT file %s\n", Pars.ROOTFile);
    printf ("presort file %s\n", presortFile);

    #if(1)
    treef = new TFile (presortFile, "recreate");
    tree = new TTree ("tree", "presorted data");

    Pars.f1->cd ();

    tree->Branch ("s_fr", &chain.s_fr, "s_fr/i");
    tree->Branch ("s_ba", &chain.s_ba, "s_ba/i");

    tree->Branch ("recoil", &chain.recoil,
                    "ts/l:en/i:pu/i:left/F:right/F:x/D:d2t0/i:d2t1/i:d2t2/i:nge/i:geehi[15]/L:tge[15]/l:getid[15]/i:traceLen/i:trace_fr[256]/S:trace_ba[256]/S");

    //tree->Branch("recoil",&chain.recoil,"ts/l:en/i:toten/i:pu:right:left:ppacde:ppacde2:icde:nge:geehi[15]/L:tge[15]/l:getid[15]/i:tof/l:d2t0/i:d2t1/i:fdecEv/i:traceLen/s:trace_fr[DSSDTRLEN]/S:trace_ba[DSSDTRLEN]/S");
    tree->Branch ("ndec", &chain.ndec, "ndec/i");

    tree->Branch ("dec1", &chain.decay[0],
                    "ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[256]/S:trace_ba[256]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/S:nsi/i:siehi[10]/L:tsi[10]/l:sitid[10]/i:d2t0/i:d2t1/i:d2t2/i");
    tree->Branch ("dec2", &chain.decay[1],
                    "ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[256]/S:trace_ba[256]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/S:nsi/i:siehi[10]/L:tsi[10]/l:sitid[10]/i:d2t0/i:d2t1/i:d2t2/i");
    tree->Branch ("dec3", &chain.decay[2],
                    "ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[256]/S:trace_ba[256]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/S:nsi/i:siehi[10]/L:tsi[10]/l:sitid[10]/i:d2t0/i:d2t1/i:d2t2/i");
    tree->Branch ("dec4", &chain.decay[3],
                    "ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[256]/S:trace_ba[256]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/S:nsi/i:siehi[10]/L:tsi[10]/l:sitid[10]/i:d2t0/i:d2t1/i:d2t2/i");
    tree->Branch ("dec5", &chain.decay[4],
                    "ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[256]/S:trace_ba[256]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/S:nsi/i:siehi[10]/L:tsi[10]/l:sitid[10]/i:d2t0/i:d2t1/i:d2t2/i");
    tree->Branch ("dec6", &chain.decay[5],
                    "ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[256]/S:trace_ba[256]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/S:nsi/i:siehi[10]/L:tsi[10]/l:sitid[10]/i:d2t0/i:d2t1/i:d2t2/i");

    tree->Branch("dec1",&chain.decay[0],"ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[1000]/S:trace_ba[1000]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/i");
    tree->Branch("dec2",&chain.decay[1],"ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[1000]/S:trace_ba[1000]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/i");
    tree->Branch("dec3",&chain.decay[2],"ts/l:en/i:pu_fr/i:pu_ba/i:time/l:traceLen/i:trace_fr[1000]/S:trace_ba[1000]/S:nge/i:geehi[15]/L:tge[15]/l:getid[15]/i");
    #endif



    //****************************\\
    // (4.3) Histo initialisation \\
    //****************************\\
    // LIKE USERINIT.H!!!
    TDirectory* tmpDir;
    TDirectory* tmpSubDir;
    TDirectory* tmpSubDir2;
    TDirectory* tmpSubDir3;
    TDirectory* tmpSubDir4;
    TDirectory* tmpSubDir5;
    TDirectory* tmpSubDir6;
    TDirectory* tmpSubDir7;
    TDirectory* tmpSubDir8;
    TDirectory* tmpSubDir9;
    TDirectory* tmpSubDir10;
    TDirectory* tmpSubDir11;
    TDirectory* tmpSubDir12;
    TDirectory* tmpSubDir13;
    TDirectory* tmpSubDir14;
    TDirectory* tmpSubDir15;
    TDirectory* tmpSubDir16;
    TDirectory* tmpSubDir17;
    TDirectory* tmpSubDir18;
    TDirectory* tmpSubDir19;
    TDirectory* tmpSubDir20;
    TDirectory* tmpSubDir21;
    TDirectory* tmpSubDir22;

    tmpDir = Pars.f1->mkdir("dfma"); // runX.root -> dfma -> rings or sects or events or events (gamma gated)
    Pars.f1->cd("dfma");

    printf("Creating histograms");
    corr_time = 1000000000;
    corr_time_short = 50000000;
    //Clovers
    char str_1[50];

    // ------------------------
    // Primary analysis objects
    // ------------------------
    // ##### Pre event reconstruction hists #####

    // 2. Sector ID vs Time-Over-Threshold analogue spectrum of trace tail integrals.
    // entries comes from integrating the tail from bin 815 to 970 for every trace
    tmpSubDir = Pars.f1->mkdir("dfma/rawDSSD");
    Pars.f1->cd("dfma/rawDSSD");
    h2_sect_vs_trace_tail_integ = mkTH2F((char*) "sect_vs_trace_tail_integ", (char*) "sect_vs_trace_tail_integ", 32, 0, 32, 1000, 0, 1E6);
    h2_sect_vs_trace_tail_integ->SetYTitle("energy spec [arb units]");
    h2_sect_vs_trace_tail_integ->SetXTitle("sect ID");

    // 3. Same as 2. but for rings
    h2_ring_vs_trace_tail_integ = mkTH2F((char*) "ring_vs_trace_tail_integ", (char*) "ring_vs_trace_tail_integ", 25, 0, 25, 1000, 0, 1E6);
    h2_ring_vs_trace_tail_integ->SetYTitle("energy spec [arb units]");
    h2_ring_vs_trace_tail_integ->SetXTitle("ring ID");

    // 4. Sector ID vs Time Over Threshold (TOT) TH1F of the traces
    // h2_sect_vs_time_over_thresh = mkTH2F((char*) "sect_vs_trace_time_over_thresh_TH1", (char*) "sect_vs_trace_time_over_thresh_TH1", 900, 0, 900, 32, 0, 32);
    // h2_sect_vs_time_over_thresh->SetXTitle("energy spec [arb units]");
    // h2_sect_vs_time_over_thresh->SetYTitle("sect ID");
    
    // 5. Same as 4. but for rings
    // h2_ring_vs_time_over_thresh = mkTH2F((char*) "ring_vs_trace_time_over_thresh_TH1", (char*) "ring_vs_trace_time_over_thresh_TH1", 900, 0, 900, 25, 0, 25);
    // h2_ring_vs_time_over_thresh->SetXTitle("energy spec [arb units]");
    // h2_ring_vs_time_over_thresh->SetYTitle("ring ID");

    // 6. Ring trace E (tail int) vs sector trace E
    h2_ring_trE_vs_sect_trE = mkTH2F((char*) "rings_vs_sectors_E_trace_tail_integ", (char*) "rings_vs_sectors_E_trace_tail_integ", 1000, 0, 1E6, 1000, 0, 1E6);
    h2_ring_trE_vs_sect_trE->SetXTitle("sect E spec");
    h2_ring_trE_vs_sect_trE->SetYTitle("ring E spec");

    // 13. TH1 of ring E
    h1_ringE = mkTH1D((char*) "ringESpectrum", (char*) "ringESpectrum", 10000, 0, 1.E6);
    h1_ringE->SetXTitle("Energy [arb]");
    h1_ringE->SetYTitle("#");

    // 14. TH1 of sect E
    h1_sectE = mkTH1D((char*) "sectESpectrum", (char*) "sectESpectrum", 10000, 0, 1.E6);
    h1_sectE->SetXTitle("Energy [arb]");
    h1_sectE->SetYTitle("#");

    // 21. TH1 of ring hit multiplicity
    h1_ringMult = mkTH1D((char*) "ringHitMult", (char*) "ringHitMult", 10, 0., 10.);
    h1_ringMult->SetXTitle("ring hit multiplicity");
    h1_ringMult->SetYTitle("#");

    // 22. TH1 of sect hit multiplicity
    h1_sectMult = mkTH1D((char*) "sectHitMult", (char*) "sectHitMult", 10, 0., 10.);
    h1_sectMult->SetXTitle("sect hit multiplicity");
    h1_sectMult->SetYTitle("#");

    // 23. TH2 or ring mult vs sect mult
    h2_ringMult_sectMult = mkTH2F((char*) "ringMultsectMult", (char*) "ringMultsectMult", 10, 0., 10., 10, 0., 10.);
    h2_ringMult_sectMult->SetXTitle("sect hit multiplicity");
    h2_ringMult_sectMult->SetYTitle("ring hit multiplicity");

    // 7. Hit (r, phi), and number as colz
    h2_phi_r_hitpat = mkTH2F((char*) "sect_ring_hit_pattern", (char*) "sect_ring_hit_pattern", 32, 0., 2.*TMath::Pi(), 36, 0., 36.); // r has spare bins
    // h2_phi_r_hitpat = mkTH2F((char*) "sect_ring_hit_pattern", (char*) "sect_ring_hit_pattern", 72, -36., 36., 72, -36., 36.); // r has spare bins
    h2_phi_r_hitpat->SetXTitle("sect");
    h2_phi_r_hitpat->SetYTitle("r");

    // 61. Ring ID vs Ring ID raw dssd
    h2_ring_vs_ring_rawDSSD = mkTH2F((char*) "ring_vs_ring_rawDSSD", (char*) "ring_vs_ring_rawDSSD", 25, 0., 25., 25, 0., 25.);
    h2_ring_vs_ring_rawDSSD->SetXTitle("Ring ID");
    h2_ring_vs_ring_rawDSSD->SetYTitle("Ring ID");

    // 38.2 TH1 of delta of timestamps between corresponding sector and ring sub ev's
    h1_d_TS_frontBack_raw = mkTH1D((char*) "d_sect_ring_timestamps", (char*) "d_sect_ring_timestamps", 100, -50., 50.);
    h1_d_TS_frontBack_raw->SetXTitle("(Ring TS - Sect TS) [10ns]");
    h1_d_TS_frontBack_raw->SetYTitle("#");

    // 65. DSSD Channels before map file
    h1_dssd_raw_channels = mkTH1D((char*)"dssd_raw_channels", (char*)"dssd_raw_channels", 321, 0., 321.);
    h1_dssd_raw_channels->SetXTitle("dssd channel number");
    h1_dssd_raw_channels->SetYTitle("counts");

    // 66. DSSD Channels after map file
    h1_dssd_rings_postMap = mkTH1D((char*)"dssd_rings_postMap", (char*)"dssd_rings_postMap", 321, 0., 321.);
    h1_dssd_rings_postMap->SetXTitle("dssd channel number");
    h1_dssd_rings_postMap->SetYTitle("counts");

    // 67. DSSD Channels after map file
    h1_dssd_sects_postMap = mkTH1D((char*)"dssd_sects_postMap", (char*)"dssd_sects_postMap", 321, 0., 321.);
    h1_dssd_sects_postMap->SetXTitle("dssd channel number");
    h1_dssd_sects_postMap->SetYTitle("counts");

    Pars.f1->cd(); // Leave rawDSSD folder


    // ##### Mult 2 hists #####
    // Higher multiplicity + nearest neighbour check, GCut, Hg gamma gate
    // Change folder
    tmpSubDir2 = Pars.f1->mkdir("dfma/events-mult2");
    Pars.f1->cd("dfma/events-mult2");

    // 76. Ring E vs Sect # for thesis
    h2_sectE_vs_sectID = mkTH2F((char*) "sectE_vs_sectID", (char*) "sectE_vs_sectID", 32, 0, 32, 1000, 0, 1E6);
    h2_sectE_vs_sectID->SetXTitle("Sect ID");
    h2_sectE_vs_sectID->SetYTitle("Sect E [arb.]");
    h2_ringE_vs_sectID = mkTH2F((char*) "ringE_vs_sectID", (char*) "ringE_vs_sectID", 32, 0, 32, 1000, 0, 1E6);
    h2_ringE_vs_sectID->SetXTitle("Sect ID");
    h2_ringE_vs_sectID->SetYTitle("Ring E [arb.]");

    // 24. Sector ID, E TH2 (post GCut, Doppler corrected gamma gate, multiplicity check). Like hist 2.
    h2_sectE_vs_ID_postSort = mkTH2F((char*) "sectE_vs_ID_postSort", (char*) "sectE_vs_ID_postSort", 32, 0, 32, 1000, 0, 1E6);
    h2_sectE_vs_ID_postSort->SetXTitle("sect ID");
    h2_sectE_vs_ID_postSort->SetYTitle("sect E []");

    // 25. Same as 24 for rings
    h2_ringE_vs_ID_postSort = mkTH2F((char*) "ringE_vs_ID_postSort", (char*) "ringE_vs_ID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_ringE_vs_ID_postSort->SetXTitle("ring ID");
    h2_ringE_vs_ID_postSort->SetYTitle("ring E []");

    // 25.2 Same as 25 but sector E with ring ID
    h2_sectE_vs_ringID_postSort = mkTH2F((char*) "sectE_vs_ringID_postSort", (char*) "sectE_vs_ringID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_sectE_vs_ringID_postSort->SetXTitle("ring ID");
    h2_sectE_vs_ringID_postSort->SetYTitle("Sect E []");

    // 49. TH2 of ring E vs ring ID (not PID gated), post sort
    h2_ringE_vs_ringID_noPID_postSort = mkTH2F((char*) "ringE_vs_ringID_noPID_postSort", (char*) "ringE_vs_ringID_noPID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_ringE_vs_ringID_noPID_postSort->SetXTitle("ring ID");
    h2_ringE_vs_ringID_noPID_postSort->SetYTitle("ring E []");
    // 49.2 TH2 of sect E vs ring ID (not PID gated), post sort
    h2_sectE_vs_ringID_noPID_postSort = mkTH2F((char*) "sectE_vs_ringID_noPID_postSort", (char*) "sectE_vs_ringID_noPID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_sectE_vs_ringID_noPID_postSort->SetXTitle("ring ID");
    h2_sectE_vs_ringID_noPID_postSort->SetYTitle("sect E []");

    // 64. Sect E vs ring # PID ( .1 Sn only and .2 Hg only)
    // 64.1
    h2_sectE_vs_ring_PID_postSort_targ = mkTH2F((char*) "sectE_vs_ringID_PID_postSort_targ", (char*) "sectE_vs_ringID_PID_postSort_targ", 25, 0, 25, 1000, 0, 1E6);
    h2_sectE_vs_ring_PID_postSort_targ->SetXTitle("ring");
    h2_sectE_vs_ring_PID_postSort_targ->SetYTitle("sect E [arb]");
    // 64.2
    h2_sectE_vs_ring_PID_postSort_beam = mkTH2F((char*) "sectE_vs_ringID_PID_postSort_beam", (char*) "sectE_vs_ringID_PID_postSort_beam", 25, 0, 25, 1000, 0, 1E6);
    h2_sectE_vs_ring_PID_postSort_beam->SetXTitle("ring");
    h2_sectE_vs_ring_PID_postSort_beam->SetYTitle("sect E [arb]");

    // 26.1, .2 Ring tr E vs sect tr E (post GCut, Doppler corrected gamma gate, mult check) like hist 6
    h2_ringE_sectE = mkTH2F((char*) "ringE_vs_sectorE", (char*) "ringE_vs_sectorE", 1600, 0, 1.6E6, 1600, 0, 1.6E6);
    h2_ringE_sectE->SetXTitle("sect E spec []");
    h2_ringE_sectE->SetYTitle("ring E spec []");

    h2_ringE_sectE_addback = mkTH2F((char*) "ringE_vs_sectorE_addback", (char*) "ringE_vs_sectorE_addback", 1600, 0, 1.6E6, 1600, 0, 1.6E6);
    h2_ringE_sectE_addback->SetXTitle("sect E spec []");
    h2_ringE_sectE_addback->SetYTitle("ring E spec []");

    h2_ringE_sectE_addback_w_good = mkTH2F((char*) "ringE_vs_sectorE_addback_w_good", (char*) "ringE_vs_sectorE_addback_with_good_data", 1600, 0, 1.6E6, 1600, 0, 1.6E6);
    h2_ringE_sectE_addback_w_good->SetXTitle("sect E spec []");
    h2_ringE_sectE_addback_w_good->SetYTitle("ring E spec []");

    h2_ringE_sectE_addback_w_good_Egate = mkTH2F((char*) "ringE_vs_sectorE_addback_w_good_Egated", (char*) "ringE_vs_sectorE_addback_with_good_data_energy_gate", 1600, 0, 1.6E6, 1600, 0, 1.6E6);
    h2_ringE_sectE_addback_w_good_Egate->SetXTitle("sect E spec []");
    h2_ringE_sectE_addback_w_good_Egate->SetYTitle("ring E spec []");

    h2_ringE_sectE_postSort_gated = mkTH2F((char*) "ringE_vs_sectorE_postSort_gated", (char*) "ringE_vs_sectorE_postSort_gated", 1600, 0, 1.6E6, 1600, 0, 1.6E6);
    h2_ringE_sectE_postSort_gated->SetXTitle("sect E spec []");
    h2_ringE_sectE_postSort_gated->SetYTitle("ring E spec []");

    h2_ringE_sectE_postSort_PID = mkTH2F((char*) "ringE_vs_sectorE_postSort_PID", (char*) "ringE_vs_sectorE_postSort_PID", 1600, 0, 1.6E6, 1600, 0, 1.6E6);
    h2_ringE_sectE_postSort_PID->SetXTitle("sect E spec []");
    h2_ringE_sectE_postSort_PID->SetYTitle("ring E spec []");

    // 27. r,phi hit pattern (post GCut, Doppler corrected gamma gate, mult check) like hist 7
    h2_hitpat_postSort = mkTH2F((char*) "sect_ring_hit_pattern_postSort", (char*) "sect_ring_hit_pattern_postSort", 32, 0., 2.*TMath::Pi(), 36, 0., 36.); // r has spare bins
    h2_hitpat_postSort->SetXTitle("sect");
    h2_hitpat_postSort->SetYTitle("r");

    // 8. TH1 of delta of timestamps between corresponding sector and ring sub ev's
    h1_d_TS_frontBack = mkTH1D((char*) "d_sect_ring_timestamps", (char*) "d_sect_ring_timestamps", 100, -50., 50.);
    h1_d_TS_frontBack->SetXTitle("(Ring TS - Sect TS) [10ns]");
    h1_d_TS_frontBack->SetYTitle("#");

    // 75. dT ring ring for addback debugging
    h1_dT_ring_ring = mkTH1D((char*) "d_ring_ring_timestamps", (char*) "d_ring_ring_timestamps", 100, -5., 5.);
    h1_dT_ring_ring->SetXTitle("Ring TS[i] - RingTS[j] [10ns]");
    h1_dT_ring_ring->SetYTitle("#");

    // 9. Data from hist 8 on X, delta in E between rings/sects on Y
    h2_d_ts_d_E = mkTH2F((char*) "delta(E)_vs_delta(TS)_for_fr/ba", (char*) "delta(E)_vs_delta(TS)_for_fr/ba", 100, -50., 50., 2000, -150000., 150000);
    h2_d_ts_d_E->SetXTitle("(Ring TS - Sect TS) [10ns]");
    h2_d_ts_d_E->SetYTitle("(Sect E - Ring E) [arb]");

    // 10. Data from hist 8 on X, mean E between rings/sects on Y
    h2_d_ts_mean_E = mkTH2F((char*) "mean(E)_vs_delta(TS)_for_fr/ba", (char*) "mean(E)_vs_delta(TS)_for_fr/ba", 100, -50., 50., 1000, 0., 400000);
    h2_d_ts_mean_E->SetXTitle("(Ring TS - Sect TS) [10ns]");
    h2_d_ts_mean_E->SetYTitle("(Sect E + Ring E)/2 [arb]");

    // 11. Data from hist 8 on X, ring number on Y
    h2_d_ts_vs_ring = mkTH2F((char*) "ring_vs_delta(TS)_for_fr/ba", (char*) "ring_vs_delta(TS)_for_fr/ba", 100, -50., 50., 26, 0., 26.);
    h2_d_ts_vs_ring->SetXTitle("(Ring TS - Sect TS) [10ns]");
    h2_d_ts_vs_ring->SetYTitle("Ring #");

    // 12. Data from hist 8 on X, sect number on Y
    h2_d_ts_vs_sect = mkTH2F((char*) "sect_vs_delta(TS)_for_fr/ba", (char*) "sect_vs_delta(TS)_for_fr/ba", 100, -50., 50., 33, 0., 33.);
    h2_d_ts_vs_sect->SetXTitle("(Ring TS - Sect TS) [10ns]");
    h2_d_ts_vs_sect->SetYTitle("Sect #");

    // 35. TH1 of ring hit multiplicity
    h1_ringMult_postSort = mkTH1D((char*) "ringHitMultPostSort", (char*) "ringHitMult", 10, 0., 10.);
    h1_ringMult_postSort->SetXTitle("ring hit multiplicity");
    h1_ringMult_postSort->SetYTitle("#");

    // 36. TH1 of sect hit multiplicity
    h1_sectMult_postSort = mkTH1D((char*) "sectHitMultPostSort", (char*) "sectHitMult", 10, 0., 10.);
    h1_sectMult_postSort->SetXTitle("sect hit multiplicity");
    h1_sectMult_postSort->SetYTitle("#");

    // 37. TH2 or ring mult vs sect mult
    h2_ringMult_sectMult_postSort = mkTH2F((char*) "ringMultsectMultPostSort", (char*) "ringMultsectMult", 10, 0., 10., 10, 0., 10.);
    h2_ringMult_sectMult_postSort->SetXTitle("sect hit multiplicity");
    h2_ringMult_sectMult_postSort->SetYTitle("ring hit multiplicity");

    // 15. TH1 of n(gammas)
    h1_ngammas = mkTH1D((char*) "ng", (char*) "n(gammas)", 20, 0., 10.);
    h1_ngammas->SetXTitle("n(gammas)/event []");
    h1_ngammas->SetYTitle("#");

    // 42. TH2 of ring multiplicity vs ring E, post sort
    h2_ringMult_ringE_postSort = mkTH2F((char*) "ringMult-ringE-postSort", (char*) "ringMult-ringE-postSort", 10000, 0., 1.E6, 8, 0., 8.);
    h2_ringMult_ringE_postSort->SetXTitle("ring E []");
    h2_ringMult_ringE_postSort->SetYTitle("ring Multiplicity");

    // 43. TH2 of sect mult vs sect E, post sort
    h2_sectMult_sectE_postSort = mkTH2F((char*) "sectMult-sectE-postSort", (char*) "sectMult-sectE-postSort", 10000, 0., 1.E6, 8, 0., 8.);
    h2_sectMult_sectE_postSort->SetXTitle("sect E []");
    h2_sectMult_sectE_postSort->SetYTitle("sect Multiplicity");

    // 45. TH2 of hit mult (i.e. n(sub ev)) vs sect E, post sort
    h2_hitMult_sectE_postSort = mkTH2F((char*) "hitMult-sectE-postSort", (char*) "hitMult-sectE-postSort", 10000, 0., 1.E6, 8, 0., 8.);
    h2_hitMult_sectE_postSort->SetXTitle("sect E []");
    h2_hitMult_sectE_postSort->SetYTitle("hit Multiplicity");

    // 56. TH2 of ring# vs ring# for mult 2 events
    h2_ring_vs_ring_postSort = mkTH2F((char*) "ring_vs_ring_postSort", (char*) "ring_vs_ring_postSort", 25, 0., 25., 25, 0., 25.);
    h2_ring_vs_ring_postSort->SetXTitle("subEv i ring # []");
    h2_ring_vs_ring_postSort->SetYTitle("subEv j ring # []");

    // 57. TH2 of sect# vs sect# for mult 2 events
    h2_sect_vs_sect_postSort = mkTH2F((char*) "sect_vs_sect_postSort", (char*) "sect_vs_sect_postSort", 32, 0., 32., 32, 0., 32.);
    h2_sect_vs_sect_postSort->SetXTitle("subEv i sect # []");
    h2_sect_vs_sect_postSort->SetYTitle("subEv j sect # []");

    // ##### GS data for use within DFMA #####
    // 68. Time random gamma background
    h1_gamma_time_rand_bg = mkTH1D((char*) "h1_gamma_time_rand_bg", (char*) "h1_gamma_time_rand_bg", 8192, 0., 8192.);
    h1_gamma_time_rand_bg->SetXTitle("E(gamma) [keV]");
    h1_gamma_time_rand_bg->SetYTitle("#");

    // 69. Time random gamma background, beam doppler
    h1_gamma_time_rand_bg_beamDopp = mkTH1D((char*) "h1_gamma_time_rand_bg_beamDopp", (char*) "h1_gamma_time_rand_bg_beamDopp", 8192, 0., 8192.);
    h1_gamma_time_rand_bg_beamDopp->SetXTitle("E(gamma) [keV]");
    h1_gamma_time_rand_bg_beamDopp->SetYTitle("#");

    // 70. Time random gamma background, targ doppler
    h1_gamma_time_rand_bg_targDopp = mkTH1D((char*) "h1_gamma_time_rand_bg_targDopp", (char*) "h1_gamma_time_rand_bg_targDopp", 8192, 0., 8192.);
    h1_gamma_time_rand_bg_targDopp->SetXTitle("E(gamma) [keV]");
    h1_gamma_time_rand_bg_targDopp->SetYTitle("#");

    // 16.1 TH1 of Doppler corrected gammas
    h1_ehiG_beamDopp = mkTH1D((char*) "h1_ehiG_beamDopp", (char*) "h1_ehiG_beamDopp", 8192, 0., 8192.);
    h1_ehiG_beamDopp->SetXTitle("E(gamma) Dopp [keV]");
    h1_ehiG_beamDopp->SetYTitle("#");

    // 16.2 TH1 of Doppler corrected gammas
    h1_ehiG_targDopp = mkTH1D((char*) "h1_ehiG_targDopp", (char*) "h1_ehiG_targDopp", 8192, 0., 8192.);
    h1_ehiG_targDopp->SetXTitle("E(gamma) Dopp [keV]");
    h1_ehiG_targDopp->SetYTitle("#");

    // 16.3 TH1 of Doppler corrected gammas
    h1_ehiG_noDopp = mkTH1D((char*) "h1_ehiG_noDopp", (char*) "h1_ehiG_noDopp", 8192, 0., 8192.);
    h1_ehiG_noDopp->SetXTitle("E(gamma) [keV]");
    h1_ehiG_noDopp->SetYTitle("#");

    // 17.1 TH2 of Doppler corrected gammas and GS ID.
    h2_ehiG_beamDopp_GSID = mkTH2F((char*) "ehiG-beamDopp-GSID", (char*) "ehiG-beamDopp-GSID", 8192, 0., 8192., 120, 0., 120.);
    h2_ehiG_beamDopp_GSID->SetXTitle("E(gamma) Dopp [keV]");
    h2_ehiG_beamDopp_GSID->SetYTitle("Gammasphere ID");

    // 17.2 TH2 of Doppler corrected gammas and GS ID.
    h2_ehiG_targDopp_GSID = mkTH2F((char*) "ehiG-targDopp-GSID", (char*) "ehiG-targDopp-GSID", 8192, 0., 8192., 120, 0., 120.);
    h2_ehiG_targDopp_GSID->SetXTitle("E(gamma) Dopp [keV]");
    h2_ehiG_targDopp_GSID->SetYTitle("Gammasphere ID");

    // 18. TH1 of gamma theta (derived from GS ID)
    h1_gammaTheta = mkTH1D((char*) "gammaTheta", (char*) "gammaTheta", 180, 0., 1.*M_PI);
    h1_gammaTheta->SetXTitle("Gam Theta [rad]");
    h1_gammaTheta->SetYTitle("#");

    // 19. TH1 of gamma phi (derived from GS ID)
    h1_gammaPhi = mkTH1D((char*) "gammaPhi", (char*) "gammaPhi", 90, 0., 2.*M_PI);
    h1_gammaPhi->SetXTitle("Gam Phi [rad]");
    h1_gammaPhi->SetYTitle("#");

    // 39. TH1 of delta(TS(gamma,dssd front))
    h1_d_TS_gammaDSSD_postSort = mkTH1D((char*) "delta_TS_gammaDSSD_postSort", (char*) "delta_TS_gammaDSSD_postSort", 150, -50., 100.);
    h1_d_TS_gammaDSSD_postSort->SetXTitle("TS(gamma) - TS(DSSD) [10ns]");
    h1_d_TS_gammaDSSD_postSort->SetYTitle("#");

    // 1. Gamma-Ion dT vs Digitiser Energy
    h2_dTgdssd_ehi = mkTH2F ((char *) "dTgdssd_ehi", (char *) "dTgdssd_ehi", 400, -200, 200, 4000, 0, 4000); // Args: obj name, label, x0, x1, nXBins, y0, y1, nYBins
    h2_dTgdssd_ehi->SetXTitle("dT gamma and dssd [10ns]");
    h2_dTgdssd_ehi->SetYTitle("digitiser E []");

    // 20.1 TH2 gamma gamma (doppler corrected)
    h2_gg_beamDopp = mkTH2F((char*) "gamgam-beamDopp", (char*) "gamgam-beamDopp", 4096, 0., 4096., 4096, 0., 4096.);
    h2_gg_beamDopp->SetXTitle("E(gamma1) Dopp [keV]");
    h2_gg_beamDopp->SetYTitle("E(gamma2) Dopp [keV]");

    // 20.2 TH2 gamma gamma (doppler corrected)
    h2_gg_targDopp = mkTH2F((char*) "gamgam-targDopp", (char*) "gamgam-targDopp", 4096, 0., 4096., 4096, 0., 4096.);
    h2_gg_targDopp->SetXTitle("E(gamma1) Dopp [keV]");
    h2_gg_targDopp->SetYTitle("E(gamma2) Dopp [keV]");

    // 46.1 TH1 of lab theta(gamma<-->beamLike), post sort
    h1_lab_theta_gamma_beam_postSort = mkTH1D((char*) "theta-gamma-beam", (char*) "theta-gamma-beam", 180, 0., 2.*M_PI);
    h1_lab_theta_gamma_beam_postSort->SetXTitle("lab angle gamma, beam [rad]");
    h1_lab_theta_gamma_beam_postSort->SetYTitle("#");

    // 46.2 TH1 of lab theta(gamma<-->targLike), post sort
    h1_lab_theta_gamma_target_postSort = mkTH1D((char*) "theta-gamma-targ", (char*) "theta-gamma-targ", 180, 0., 2.*M_PI);
    h1_lab_theta_gamma_target_postSort->SetXTitle("lab angle gamma, target [rad]");
    h1_lab_theta_gamma_target_postSort->SetYTitle("#");

    // 53. TH1 of angle between beam and target, post sort
    h1_lab_theta_beam_target_postSort = mkTH1D((char*) "theta-beam-targ", (char*) "theta-beam-targ", 360, 0., 2.*M_PI);
    h1_lab_theta_beam_target_postSort->SetXTitle("lab angle beam, target [rad]");
    h1_lab_theta_beam_target_postSort->SetYTitle("#");

    // 54. TH1 of angle between beam and target, post sort, gamma gated
    h1_lab_theta_beam_target_ggate_postSort = mkTH1D((char*) "theta-beam-targ-ggated", (char*) "theta-beam-targ-ggated", 360, 0., 2.*M_PI);
    h1_lab_theta_beam_target_ggate_postSort->SetXTitle("lab angle beam, target [rad]");
    h1_lab_theta_beam_target_ggate_postSort->SetYTitle("#");

    // 55.1 .2 TH2 of gamma energy vs DSSD ring number (Dopp corrected, uncorrected respectively)
    h2_Egamma_ring_beamDopp_postSort = mkTH2F((char*) "Egamma-vs-ring-beamDopp", (char*) "Egamma-vs-ring-beamDopp", 25, 0., 24., 2048, 0., 2048);
    h2_Egamma_ring_beamDopp_postSort->SetXTitle("ring # []");
    h2_Egamma_ring_beamDopp_postSort->SetYTitle("E gamma (dopp) [keV]");
    h2_Egamma_ring_targDopp_postSort = mkTH2F((char*) "Egamma-vs-ring-targDopp", (char*) "Egamma-vs-ring-targDopp", 25, 0., 24., 2048, 0., 2048);
    h2_Egamma_ring_targDopp_postSort->SetXTitle("ring # []");
    h2_Egamma_ring_targDopp_postSort->SetYTitle("E gamma (dopp) [keV]");
    h2_Egamma_ring_noDopp_postSort = mkTH2F((char*) "Egamma-vs-ring-noDopp", (char*) "Egamma-vs-ring-noDopp", 25, 0., 24., 2048, 0., 2048);
    h2_Egamma_ring_noDopp_postSort->SetXTitle("ring # []");
    h2_Egamma_ring_noDopp_postSort->SetYTitle("E gamma [keV]");

    // Put in sub folder so the phi angle can be iterated over to investigate offset
    tmpSubDir5 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate");
    
    tmpSubDir6 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate/beam-dopp");
    tmpSubDir7 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate/beam-raw");
    tmpSubDir8 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate/target-dopp");
    tmpSubDir9 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate/target-raw");

    Pars.f1->cd("dfma/events-mult2/phi-iterate");

    for(int i_phi=0; i_phi<32; i_phi++){	
	    char str1[64];
        sprintf(str1,"cos_lab_theta_gamma_beam_vs_Edopp_phiOffset%i", i_phi);

        char str2[64];
        sprintf(str2,"cos_lab_theta_gamma_target_vs_Edopp_phiOffset%i", i_phi);

        char str3[64];
        sprintf(str3,"cos_lab_theta_gamma_beam_vs_E_phiOffset%i", i_phi);

        char str4[64];
        sprintf(str4,"cos_lab_theta_gamma_target_vs_E_phiOffset%i", i_phi);

        Pars.f1->cd("dfma/events-mult2/phi-iterate/beam-dopp");
        // 47.1 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) Dopp, post sort
        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort[i_phi] = mkTH2F(str1, str1, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort[i_phi]->SetXTitle("E(gamma) [keV]");
        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort[i_phi]->SetYTitle("Cos(lab theta gamma, beamlike) []");

        Pars.f1->cd("dfma/events-mult2/phi-iterate/target-dopp");
        // 47.2 TH2 of cos(theta(gamma,targLike)) vs E(gamma) Dopp, post sort
        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort[i_phi] = mkTH2F(str2, str2, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort[i_phi]->SetXTitle("E(gamma) [keV]");
        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort[i_phi]->SetYTitle("Cos(lab theta gamma, targetlike) []");

        Pars.f1->cd("dfma/events-mult2/phi-iterate/beam-raw");
        // 48.1 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) no Dopp, post sort
        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort[i_phi] = mkTH2F(str3, str3, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort[i_phi]->SetXTitle("E(gamma) raw [keV]");
        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort[i_phi]->SetYTitle("Cos(lab theta gamma, beamlike) []");

        Pars.f1->cd("dfma/events-mult2/phi-iterate/target-raw");
        // 48.2 TH2 of cos(theta(gamma,targLike)) vs E(gamma) no Dopp, post sort
        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort[i_phi] = mkTH2F(str4, str4, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort[i_phi]->SetXTitle("E(gamma) raw [keV]");
        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort[i_phi]->SetYTitle("Cos(lab theta gamma, targetlike) []");
    }
    Pars.f1->cd();

    tmpSubDir18 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate-sect3");
    tmpSubDir19 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate-sect3/beam-dopp");
    tmpSubDir20 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate-sect3/beam-raw");
    tmpSubDir21 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate-sect3/target-dopp");
    tmpSubDir22 = Pars.f1->mkdir("dfma/events-mult2/phi-iterate-sect3/target-raw");

    Pars.f1->cd("dfma/events-mult2/phi-iterate-sect3");

    for(int i_phi=0; i_phi<32; i_phi++){	
	    char str1[64];
        sprintf(str1,"sect3_cos_lab_theta_gamma_beam_vs_Edopp_phiOffset%i", i_phi);

        char str2[64];
        sprintf(str2,"sect3_cos_lab_theta_gamma_target_vs_Edopp_phiOffset%i", i_phi);

        char str3[64];
        sprintf(str3,"sect3_cos_lab_theta_gamma_beam_vs_E_phiOffset%i", i_phi);

        char str4[64];
        sprintf(str4,"sect3_cos_lab_theta_gamma_target_vs_E_phiOffset%i", i_phi);

        Pars.f1->cd("dfma/events-mult2/phi-iterate-sect3/beam-dopp");
        // 47.1 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) Dopp, post sort
        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort_Sect3[i_phi] = mkTH2F(str1, str1, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort_Sect3[i_phi]->SetXTitle("E(gamma) [keV]");
        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort_Sect3[i_phi]->SetYTitle("Cos(gamma-beam) []");

        Pars.f1->cd("dfma/events-mult2/phi-iterate-sect3/target-dopp");
        // 47.2 TH2 of cos(theta(gamma,targLike)) vs E(gamma) Dopp, post sort
        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort_Sect3[i_phi] = mkTH2F(str2, str2, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort_Sect3[i_phi]->SetXTitle("E(gamma) [keV]");
        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort_Sect3[i_phi]->SetYTitle("Cos(gamma-targ) []");

        Pars.f1->cd("dfma/events-mult2/phi-iterate-sect3/beam-raw");
        // 48.1 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) no Dopp, post sort
        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort_Sect3[i_phi] = mkTH2F(str3, str3, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort_Sect3[i_phi]->SetXTitle("E(gamma) raw [keV]");
        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort_Sect3[i_phi]->SetYTitle("Cos(gamma-beam) []");

        Pars.f1->cd("dfma/events-mult2/phi-iterate-sect3/target-raw");
        // 48.2 TH2 of cos(theta(gamma,targLike)) vs E(gamma) no Dopp, post sort
        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort_Sect3[i_phi] = mkTH2F(str4, str4, 8192, 0., 8192., 40, -1., 1.);
        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort_Sect3[i_phi]->SetXTitle("E(gamma) raw [keV]");
        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort_Sect3[i_phi]->SetYTitle("Cos(gamma-targ) []");
    }


    Pars.f1->cd();

    // Investigate weird peak in angular distribution of theta(gamma,ion)
    tmpSubDir10 = Pars.f1->mkdir("dfma/events-mult2/angDistPeak");
    Pars.f1->cd("dfma/events-mult2/angDistPeak");

    // 50.1 .2 TH2 of ring, ringE for events in the unphysical peak in the distribution of theta(gamma, ion) for beam, target
    h2_ringE_vs_ID_postSort_beam_thetaInvestigation = mkTH2F((char*) "ringE_vs_ID_postSort_beamThetaInvestigation", (char*) "ringE_vs_ID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_ringE_vs_ID_postSort_beam_thetaInvestigation->SetXTitle("ring ID");
    h2_ringE_vs_ID_postSort_beam_thetaInvestigation->SetYTitle("E []");
    h2_ringE_vs_ID_postSort_target_thetaInvestigation = mkTH2F((char*) "ringE_vs_ID_postSort_targetThetaInvestigation", (char*) "ringE_vs_ID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_ringE_vs_ID_postSort_target_thetaInvestigation->SetXTitle("ring ID");
    h2_ringE_vs_ID_postSort_target_thetaInvestigation->SetYTitle("E []");

    // 51.1 .2 TH2 of sect, sectE for events in the unphysical peak in the distribution of theta(gamma, ion) for beam, target
    h2_sectE_vs_ID_postSort_beam_thetaInvestigation = mkTH2F((char*) "sectE_vs_ID_postSort_beamThetaInvestigation", (char*) "sectE_vs_ID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_sectE_vs_ID_postSort_beam_thetaInvestigation->SetXTitle("sect ID");
    h2_sectE_vs_ID_postSort_beam_thetaInvestigation->SetYTitle("E []");
    h2_sectE_vs_ID_postSort_target_thetaInvestigation = mkTH2F((char*) "sectE_vs_ID_postSort_targetThetaInvestigation", (char*) "sectE_vs_ID_postSort", 25, 0, 25, 1000, 0, 1E6);
    h2_sectE_vs_ID_postSort_target_thetaInvestigation->SetXTitle("sect ID");
    h2_sectE_vs_ID_postSort_target_thetaInvestigation->SetYTitle("E []");

    // 52.1 .2 TH1 gamma spec (doppler corrected) for events in 50.1/.2 and 51.1/.2
    h1_ehiG_beamDopp_thetaInvestigation = mkTH1D((char*) "ehiG-beamDopp_thetaInvestigation", (char*) "ehiG-beamDopp", 8192, 0., 8192.);
    h1_ehiG_beamDopp_thetaInvestigation->SetXTitle("E(gamma) Dopp [keV]");
    h1_ehiG_beamDopp_thetaInvestigation->SetYTitle("#");
    h1_ehiG_targetDopp_thetaInvestigation = mkTH1D((char*) "ehiG-targetDopp_thetaInvestigation", (char*) "ehiG-targetDopp", 8192, 0., 8192.);
    h1_ehiG_targetDopp_thetaInvestigation->SetXTitle("E(gamma) Dopp [keV]");
    h1_ehiG_targetDopp_thetaInvestigation->SetYTitle("#");

    // Ring PID plots, but one per DSSD sector
    tmpSubDir11 = Pars.f1->mkdir("dfma/events-mult2/PID-ringE-sectorwise");

    Pars.f1->cd("dfma/events-mult2/PID-ringE-sectorwise");
    for(int i_phi=0; i_phi<32; i_phi++){
            char str1[64];
            sprintf(str1,"RingE-vs-Ring-PID-only-sect-%i-events", i_phi);
            // 58.
            h2_ringE_vs_ringID_postSort_sectorWise[i_phi] = mkTH2F(str1, str1, 25, 0, 25, 1000, 0, 1E6);
            h2_ringE_vs_ringID_postSort_sectorWise[i_phi]->SetXTitle("Ring #");
            h2_ringE_vs_ringID_postSort_sectorWise[i_phi]->SetYTitle("Ring E []");

    }
    Pars.f1->cd();

    // Ring PID plots, but one per DSSD sector
    tmpSubDir13 = Pars.f1->mkdir("dfma/events-mult2/PID-sectE-sectorwise");

    Pars.f1->cd("dfma/events-mult2/PID-sectE-sectorwise");
    for(int i_phi=0; i_phi<32; i_phi++){
            char str1[64];
            sprintf(str1,"SectE-vs-Ring-PID-only-sect-%i-events", i_phi);
            // 58.2
            h2_sectE_vs_ringID_postSort_sectorWise[i_phi] = mkTH2F(str1, str1, 25, 0, 25, 1000, 0, 1E6);
            h2_sectE_vs_ringID_postSort_sectorWise[i_phi]->SetXTitle("Ring #");
            h2_sectE_vs_ringID_postSort_sectorWise[i_phi]->SetYTitle("Sect E []");

    }
    Pars.f1->cd();


    // 59. Vector of TH1 of beam doppler corrected gamma spec per ring
    // 60. Vector of TH1 of target doppler corrected gamma spec per ring
    tmpSubDir12 = Pars.f1->mkdir("dfma/events-mult2/gamma-spec-ringwise");
    Pars.f1->cd("dfma/events-mult2/gamma-spec-ringwise");
    for(int i_ring=0; i_ring<25; i_ring++){
            // 59.
            char str1[64];
            sprintf(str1,"Gamma-spec-beta-beam-ring-%i", i_ring);
            h1_Egamma_beta_beam_per_ring[i_ring] = mkTH1D(str1, str1, 8192, 0., 8192.); // 1 keV binning
            h1_Egamma_beta_beam_per_ring[i_ring]->SetXTitle("Gamma energy [keV]");
            h1_Egamma_beta_beam_per_ring[i_ring]->SetYTitle("Counts []");
            // 60.
            char str2[64];
            sprintf(str2,"Gamma-spec-beta-targ-ring-%i", i_ring);
            h1_Egamma_beta_targ_per_ring[i_ring] = mkTH1D(str2, str2, 8192, 0., 8192.); // 1 keV binning
            h1_Egamma_beta_targ_per_ring[i_ring]->SetXTitle("Gamma energy [keV]");
            h1_Egamma_beta_targ_per_ring[i_ring]->SetYTitle("Counts []");

    }

    // 62. d(theta) vs d(phi) between the beam vector and the target vector
    Pars.f1->cd("dfma/events-mult2");
    h2_dTheta_dPhi_postSort = mkTH2F((char*)"dTheta_dPhi_beam_target", (char*)"dTheta_dPhi_beam_target", 50, 0., 25., 32, 0., 360.);
    h2_dTheta_dPhi_postSort->SetXTitle("theta tar - theta beam [deg]");
    h2_dTheta_dPhi_postSort->SetYTitle("phi tar - phi beam [deg]");

    // 63. PID tests
    // h2_PID_test_post = mkTH2F((char*)"PID_test_post",(char*)"PID_test_post", 25, 0, 25, 1000, 0, 1E6);
    // h2_PID_test_post->SetXTitle("Ring ID");
    // h2_PID_test_post->SetYTitle("Sect E []");
    // h2_PID_test_pre = mkTH2F((char*)"PID_test_pre",(char*)"PID_test_pre", 25, 0, 25, 1000, 0, 1E6);
    // h2_PID_test_pre->SetXTitle("Ring ID");
    // h2_PID_test_pre->SetYTitle("Sect E []");
    Pars.f1->cd();
    // 

    // ##### 2026 Gamma spectra #####
    tmpSubDir16 = Pars.f1->mkdir("dfma/events-mult2/time-rand-bg-sub-w-Doppler");
    Pars.f1->cd("dfma/events-mult2/time-rand-bg-sub-w-Doppler");

    // 71.a,b,c,d gamma spec, prompt, beam doppler across Gosia bins
    h1_gamma_prompt_beamDopp_r9_r12 = mkTH1D((char*)"h1_gamma_prompt_beamDopp_r9_r12", (char*)"h1_gamma_prompt_beamDopp_r9_r12", 8192/2, 0., 8192.); // 2 keV bins
    h1_gamma_prompt_beamDopp_r13_r16 = mkTH1D((char*)"h1_gamma_prompt_beamDopp_r13_r16", (char*)"h1_gamma_prompt_beamDopp_r13_r16", 8192/2, 0., 8192.);
    h1_gamma_prompt_beamDopp_r17_r20 = mkTH1D((char*)"h1_gamma_prompt_beamDopp_r17_r20", (char*)"h1_gamma_prompt_beamDopp_r17_r20", 8192/2, 0., 8192.);
    h1_gamma_prompt_beamDopp_r21_r24 = mkTH1D((char*)"h1_gamma_prompt_beamDopp_r21_r24", (char*)"h1_gamma_prompt_beamDopp_r21_r24", 8192/2, 0., 8192.);
    h1_gamma_prompt_beamDopp_r9_r12->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_beamDopp_r9_r12->SetYTitle("# [/2 keV]");
    h1_gamma_prompt_beamDopp_r13_r16->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_beamDopp_r13_r16->SetYTitle("# [/2 keV]");
    h1_gamma_prompt_beamDopp_r17_r20->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_beamDopp_r17_r20->SetYTitle("# [/2 keV]");
    h1_gamma_prompt_beamDopp_r21_r24->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_beamDopp_r21_r24->SetYTitle("# [/2 keV]");

    // 72.a,b,c,d gamma spec, prompt, targ doppler across Gosia bins
    h1_gamma_prompt_targDopp_r9_r12 = mkTH1D((char*)"h1_gamma_prompt_targDopp_r9_r12", (char*)"h1_gamma_prompt_targDopp_r9_r12", 8192/2, 0., 8192.);
    h1_gamma_prompt_targDopp_r13_r16 = mkTH1D((char*)"h1_gamma_prompt_targDopp_r13_r16", (char*)"h1_gamma_prompt_targDopp_r13_r16", 8192/2, 0., 8192.);
    h1_gamma_prompt_targDopp_r17_r20 = mkTH1D((char*)"h1_gamma_prompt_targDopp_r17_r20", (char*)"h1_gamma_prompt_targDopp_r17_r20", 8192/2, 0., 8192.);
    h1_gamma_prompt_targDopp_r21_r24 = mkTH1D((char*)"h1_gamma_prompt_targDopp_r21_r24", (char*)"h1_gamma_prompt_targDopp_r21_r24", 8192/2, 0., 8192.);
    h1_gamma_prompt_targDopp_r9_r12->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_targDopp_r9_r12->SetYTitle("# [/2 keV]");
    h1_gamma_prompt_targDopp_r13_r16->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_targDopp_r13_r16->SetYTitle("# [/2 keV]");
    h1_gamma_prompt_targDopp_r17_r20->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_targDopp_r17_r20->SetYTitle("# [/2 keV]");
    h1_gamma_prompt_targDopp_r21_r24->SetXTitle("E(gamma) [2 keV]"); h1_gamma_prompt_targDopp_r21_r24->SetYTitle("# [/2 keV]");

    // 73.a,b,c,d gamma spec, time random, beam doppler across Gosia bins
    h1_gamma_bg_beamDopp_r9_r12 = mkTH1D((char*)"h1_gamma_bg_beamDopp_r9_r12", (char*)"h1_gamma_bg_beamDopp_r9_r12", 8192/2, 0., 8192.); // 2 keV bins
    h1_gamma_bg_beamDopp_r13_r16 = mkTH1D((char*)"h1_gamma_bg_beamDopp_r13_r16", (char*)"h1_gamma_bg_beamDopp_r13_r16", 8192/2, 0., 8192.);
    h1_gamma_bg_beamDopp_r17_r20 = mkTH1D((char*)"h1_gamma_bg_beamDopp_r17_r20", (char*)"h1_gamma_bg_beamDopp_r17_r20", 8192/2, 0., 8192.);
    h1_gamma_bg_beamDopp_r21_r24 = mkTH1D((char*)"h1_gamma_bg_beamDopp_r21_r24", (char*)"h1_gamma_bg_beamDopp_r21_r24", 8192/2, 0., 8192.);
    h1_gamma_bg_beamDopp_r9_r12->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_beamDopp_r9_r12->SetYTitle("# [/2 keV]");
    h1_gamma_bg_beamDopp_r13_r16->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_beamDopp_r13_r16->SetYTitle("# [/2 keV]");
    h1_gamma_bg_beamDopp_r17_r20->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_beamDopp_r17_r20->SetYTitle("# [/2 keV]");
    h1_gamma_bg_beamDopp_r21_r24->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_beamDopp_r21_r24->SetYTitle("# [/2 keV]");

    // 74.a,b,c,d gamma spec, time random, targ doppler across Gosia bins
    h1_gamma_bg_targDopp_r9_r12 = mkTH1D((char*)"h1_gamma_bg_targDopp_r9_r12", (char*)"h1_gamma_bg_targDopp_r9_r12", 8192/2, 0., 8192.); // 2 keV bins
    h1_gamma_bg_targDopp_r13_r16 = mkTH1D((char*)"h1_gamma_bg_targDopp_r13_r16", (char*)"h1_gamma_bg_targDopp_r13_r16", 8192/2, 0., 8192.);
    h1_gamma_bg_targDopp_r17_r20 = mkTH1D((char*)"h1_gamma_bg_targDopp_r17_r20", (char*)"h1_gamma_bg_targDopp_r17_r20", 8192/2, 0., 8192.);
    h1_gamma_bg_targDopp_r21_r24 = mkTH1D((char*)"h1_gamma_bg_targDopp_r21_r24", (char*)"h1_gamma_bg_targDopp_r21_r24", 8192/2, 0., 8192.);
    h1_gamma_bg_targDopp_r9_r12->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_targDopp_r9_r12->SetYTitle("# [/2 keV]");
    h1_gamma_bg_targDopp_r13_r16->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_targDopp_r13_r16->SetYTitle("# [/2 keV]");
    h1_gamma_bg_targDopp_r17_r20->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_targDopp_r17_r20->SetYTitle("# [/2 keV]");
    h1_gamma_bg_targDopp_r21_r24->SetXTitle("E(gamma) [2 keV]"); h1_gamma_bg_targDopp_r21_r24->SetYTitle("# [/2 keV]");

    Pars.f1->cd();

    // 2026 Kinematics debugging
    tmpSubDir17 = Pars.f1->mkdir("dfma/events-mult2/kinematics");
    Pars.f1->cd("dfma/events-mult2/kinematics");

    // 77. Hit pattern after sorting
    h3_XYZ_target = mkTH3F((char*)"h3_XYZ_target",(char*)"XYZ of target vectors",80,-40.,40.,80,-40.,40.,40,40.,80.);
    h3_XYZ_target->SetXTitle("x (mm)");
    h3_XYZ_target->SetYTitle("y (mm)");
    h3_XYZ_target->SetZTitle("z (mm)");

    h3_XYZ_beam = mkTH3F((char*)"h3_XYZ_beam",(char*)"XYZ of beam vectors",80,-40.,40.,80,-40.,40.,160,-80.,80.);
    h3_XYZ_beam->SetXTitle("x (mm)");
    h3_XYZ_beam->SetYTitle("y (mm)");
    h3_XYZ_beam->SetZTitle("z (mm)");

    Pars.f1->cd();


    // --------------------------------------------
    // (4.4) Ring/sect traces subfolders and TH2F's
    // --------------------------------------------
    // Raw traces
    tmpSubDir3 = Pars.f1->mkdir("dfma/rawDSSD/ringTraces");
    Pars.f1->cd("dfma/rawDSSD/ringTraces");
    for(int i_ring=0; i_ring<24; i_ring++){	
	    char str[64];
	    sprintf(str,"dssd_ring_traces_%i", i_ring+1);
	    h2_ring_trace[i_ring] = new TH2F(str,str,DSSDTRLEN,0,DSSDTRLEN,2048,0,16384);
        h2_ring_trace[i_ring]->SetXTitle("time [10ns]");
        h2_ring_trace[i_ring]->SetYTitle("trace voltage [mV]");
    }
    Pars.f1->cd();
    tmpSubDir3 = Pars.f1->mkdir("dfma/rawDSSD/sectTraces");
    Pars.f1->cd("dfma/rawDSSD/sectTraces");
    for(int i_sect=0; i_sect<32; i_sect++){
	    char str[64];
	    sprintf(str,"dssd_sector_traces_%i", i_sect+1);
	    h2_sector_trace[i_sect] = new TH2F(str,str,DSSDTRLEN,0,DSSDTRLEN,2048,0,32768);
        h2_sector_trace[i_sect]->SetXTitle("time [10ns]");
        h2_sector_trace[i_sect]->SetYTitle("trace voltage [mV]");
    }
    Pars.f1->cd();

    // Mercury traces
    tmpSubDir14 = Pars.f1->mkdir("dfma/events-mult2/Hg-traces");
    Pars.f1->cd("dfma/events-mult2/Hg-traces");
    for(int i_ring=0; i_ring<24; i_ring++){ 
        char str[64];
        sprintf(str,"Hg_dssd_ring_traces_%i", i_ring+1);
        h2_Hg_ring_trace[i_ring] = new TH2F(str,str,DSSDTRLEN,0,DSSDTRLEN,2048,0,16384);
        h2_Hg_ring_trace[i_ring]->SetXTitle("time [10ns]");
        h2_Hg_ring_trace[i_ring]->SetYTitle("trace voltage [mV]");
    }
    for(int i_sect=0; i_sect<32; i_sect++){
        char str[64];
        sprintf(str,"Hg_dssd_sector_traces_%i", i_sect+1);
        h2_Hg_sector_trace[i_sect] = new TH2F(str,str,DSSDTRLEN,0,DSSDTRLEN,2048,0,32768);
        h2_Hg_sector_trace[i_sect]->SetXTitle("time [10ns]");
        h2_Hg_sector_trace[i_sect]->SetYTitle("trace voltage [mV]");
    }
    Pars.f1->cd();

    // Titanium traces
    tmpSubDir15 = Pars.f1->mkdir("dfma/events-mult2/Ti-traces");
    Pars.f1->cd("dfma/events-mult2/Ti-traces");
    for(int i_ring=0; i_ring<24; i_ring++){ 
        char str[64];
        sprintf(str,"Ti_dssd_ring_traces_%i", i_ring+1);
        h2_Ti_ring_trace[i_ring] = new TH2F(str,str,DSSDTRLEN,0,DSSDTRLEN,2048,0,16384);
        h2_Ti_ring_trace[i_ring]->SetXTitle("time [10ns]");
        h2_Ti_ring_trace[i_ring]->SetYTitle("trace voltage [mV]");
    }
    for(int i_sect=0; i_sect<32; i_sect++){
        char str[64];
        sprintf(str,"Ti_dssd_sector_traces_%i", i_sect+1);
        h2_Ti_sector_trace[i_sect] = new TH2F(str,str,DSSDTRLEN,0,DSSDTRLEN,2048,0,32768);
        h2_Ti_sector_trace[i_sect]->SetXTitle("time [10ns]");
        h2_Ti_sector_trace[i_sect]->SetYTitle("trace voltage [mV]");
    }
    Pars.f1->cd();

    //<><><><><><><><><><><><><><><><><><><><><><><><<><><><><><>
    // (4.5) Read map files (dssd_ring_calib_1977_Henderson.map)
    //<><><><><><><><><><><><><><><><><><><><><><><><<><><><><><>

    FILE *fmap1;
    char fmapname1[32];

    int strip, phystrip, thr, baseline;
    float off, gain;


    //fmap1 = fopen ("MAP_FILES/dssd_fr_calib_249md.map", "read");
    //fmap1=fopen("MAP_FILES/dssd_fr_test.map","read");
    fmap1 = fopen ("MAP_FILES/dssd_ring_calib_1977_Henderson.map", "read");

    if (fmap1 == 0)
        printf ("Failed to read mapfile...");
    if (fmap1 != 0)
        printf ("Read mapfile ok... ");

    for (i = 0; i < 161; i++){
        fscanf (fmap1, "%d %d %d %f %f %i", &strip, &phystrip, &thr, &off, &gain, &baseline);

        if (phystrip != 0){
            map_fr[strip].thr = thr;
            map_fr[strip].phystrip = phystrip;
            map_fr[strip].off = off;
            map_fr[strip].gain = gain;
            map_fr[strip].baseline = baseline;
        }
        else{
            map_fr[strip].thr = 100;
            map_fr[strip].phystrip = phystrip;
            map_fr[strip].off = 0;
            map_fr[strip].gain = 1.0;
            map_fr[strip].baseline = 0;
        }

        printf ("map front strip %d (phys strip %d) has thr %d, offset %f and gain %f and baseline %i\n", strip, phystrip, thr, off, gain, baseline);
    }

    fclose (fmap1);


    // fmap1 = fopen ("MAP_FILES/dssd_ba_calib_249md.map", "read");
    //fmap1=fopen("MAP_FILES/dssd_ba_test.map","read");
    fmap1 = fopen ("MAP_FILES/dssd_sect_calib_1977_Henderson.map", "read");

    for (i = 0; i < 161; i++){
        fscanf (fmap1, "%d %d %d %f %f %i", &strip, &phystrip, &thr, &off, &gain, &baseline);

        if (phystrip != 0){
            map_ba[strip].thr = thr;
            map_ba[strip].phystrip = phystrip;
            map_ba[strip].off = 0;
            map_ba[strip].gain = 1.0;
            map_ba[strip].baseline = baseline;
        }
        else{
            map_ba[strip].thr = 100;
            map_ba[strip].phystrip = phystrip;
            map_ba[strip].off = 0;
            map_ba[strip].gain = 1.0;
            map_ba[strip].baseline = 0;
        }
        printf ("map back strip %d (phys strip %d) has thr %d, offset %f and gain %f and baseline %i\n", strip, phystrip, thr, off, gain, baseline);
    }
    fclose (fmap1);

    // CLOVER MAP FILE
    #if(1)
        fmap1 = fopen ("MAP_FILES/clovers.map", "read");

        for (i = 0; i < 20; i++){
            fscanf (fmap1, "%d %f %f", &strip, &gain, &off);
            clmap[strip].gain = gain;
            clmap[strip].off = off;

            printf ("Clover map channel %d has offset %f and gain %f \n", strip, off, gain);
        }

        fclose (fmap1);
    #endif

    // SIBOX MAP FILE
    #if(1)
        fmap1 = fopen ("MAP_FILES/sibox_calib_250no.map", "read");
        //fmap1=fopen("MAP_FILES/sibox_test.map","read");

        for (i = 0; i < NUMSTRIPSBOX; i++){
            fscanf (fmap1, "%d %d %d %f %f %i", &strip, &phystrip, &thr, &off, &gain, &baseline);

            if (phystrip != 0){
                map_box[strip].thr = thr;
                map_box[strip].phystrip = phystrip;
                map_box[strip].off = off;
                map_box[strip].gain = gain;
                map_box[strip].baseline = baseline;
            }
            else{
                map_box[strip].thr = 100;
                map_box[strip].phystrip = phystrip;
                map_box[strip].off = 0;
                map_box[strip].gain = 1.0;
                map_box[strip].baseline = 0;
            }
            printf ("map back strip %d (phys strip %d) has thr %d, offset %f and gain %f and baseline %i\n", strip, phystrip, thr, off, gain, baseline);
        }
        fclose (fmap1);
        // window

        // = new TCUT("eftof");
        
        // ***************** 
        // (4.6) Cuts
        // *****************
        TFile *g = new TFile ("eftof", "read");
        eftof = (TCutG *) g->Get ("eftof");
        g->Close ();
        TFile *r = new TFile ("dTgdssd_gate", "read");
        dTgdssd_gate = (TCutG *) r->Get ("dTgdssd_gate");
        r->Close ();

        // ---------------------
        // DSSD Graphical cuts
        // ---------------------
        char cutfile_loc[256]; // string for absolute file path
        if(BEAMTARGETCONFIG == 0)
            sprintf(cutfile_loc,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/200Hg-Ti-SectRing-GCut.root");
        if(BEAMTARGETCONFIG == 1)
            sprintf(cutfile_loc,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/200Hg-Sn-SectRing-GCut2.root");
        if(BEAMTARGETCONFIG == 2)
            sprintf(cutfile_loc,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/202Hg-Ti-SectRing-GCut.root");


        TFile* cutfile = new TFile(cutfile_loc,"read"); // read file using its path
        dssd_cut = (TCutG*)cutfile->Get("CUTG"); // get ROOT graphical cut obj. Needs typecasting
        cutfile->Close();

        // Cuts for secondary blobs
        char cutfile_loc2[256]; // string for absolute file path
        sprintf(cutfile_loc2,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/E_dTS_blob_cut1.root");
        TFile* cutfile2 = new TFile(cutfile_loc2,"read"); // read file using its path
        dssd_sec_blob_cut1 = (TCutG*)cutfile2->Get("CUTG"); // get ROOT graphical cut obj. Needs typecasting
        cutfile2->Close();

        char cutfile_loc3[256]; // string for absolute file path
        sprintf(cutfile_loc3,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/E_dTS_blob_cut2.root");
        TFile* cutfile3 = new TFile(cutfile_loc3,"read"); // read file using its path
        dssd_sec_blob_cut2 = (TCutG*)cutfile3->Get("CUTG"); // get ROOT graphical cut obj. Needs typecasting
        cutfile3->Close();

        // ---------------------
        // PID Graphical cuts
        // ---------------------
        char cutfile_loc4[256]; // string for absolute file path
        if(BEAMTARGETCONFIG == 0 || BEAMTARGETCONFIG == 1)
            sprintf(cutfile_loc4,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Hg_PID_6Jun2025.root");
        if(BEAMTARGETCONFIG == 2 || BEAMTARGETCONFIG == 3)
            sprintf(cutfile_loc4,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Hg_PID_6Jun2025.root");

        TFile* cutfile4 = new TFile(cutfile_loc4,"read"); // read file using its path
        Hg_cut = (TCutG*)cutfile4->Get("CUTG"); // get ROOT graphical cut obj. Needs typecasting
        cutfile4->Close();

        char cutfile_loc5[256]; // string for absolute file path
        if(BEAMTARGETCONFIG == 0)
            sprintf(cutfile_loc5,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_PID_6Jun2025.root");
        if(BEAMTARGETCONFIG == 1)
            sprintf(cutfile_loc5,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/200Hg-Sn-PID-targ-v2.root");
        if(BEAMTARGETCONFIG == 2)
            sprintf(cutfile_loc5,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/202Hg-Ti-PID-targ.root");

        TFile* cutfile5 = new TFile(cutfile_loc5,"read"); // read file using its path
        target_cut = (TCutG*)cutfile5->Get("CUTG"); // get ROOT graphical cut obj. Needs typecasting
        cutfile5->Close();

        // PID just the Ti blob on ring E vs sect E
        char cutfile_EvsE_loc[256];
        
        if(BEAMTARGETCONFIG == 0) sprintf(cutfile_EvsE_loc,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Ti-locus-EvsE.root");
        if(BEAMTARGETCONFIG == 1) sprintf(cutfile_EvsE_loc,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sn-locus-EvsE.root");
        
        TFile* cutFileEvsE = new TFile(cutfile_EvsE_loc,"read");
        target_EvsE_cut = (TCutG*)cutFileEvsE->Get("CUTG");
        cutFileEvsE->Close();



        char cutfile_loc6[256]; // string for absolute file path
        sprintf(cutfile_loc6,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/200Hg-Ti-PID-contam.root");
        TFile* cutfile6 = new TFile(cutfile_loc6,"read"); // read file using its path
        contam_cut = (TCutG*)cutfile6->Get("CUTG"); // get ROOT graphical cut obj. Needs typecasting
        cutfile6->Close();

        // Construct array of traces GCuts ringwise
        char cutfile_locR7[256];
        sprintf(cutfile_locR7,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring7.root");
        TFile* fCutR7 = new TFile(cutfile_locR7, "read");
        Ring7_cut = (TCutG*)fCutR7->Get("CUTG");
        fCutR7->Close();

        char cutfile_locR9[256];
        sprintf(cutfile_locR9,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring9.root");
        TFile* fCutR9 = new TFile(cutfile_locR9, "read");
        Ring9_cut = (TCutG*)fCutR9->Get("CUTG");
        fCutR9->Close();

        char cutfile_locR10[256];
        sprintf(cutfile_locR10,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring10.root");
        TFile* fCutR10 = new TFile(cutfile_locR10, "read");
        Ring10_cut = (TCutG*)fCutR10->Get("CUTG");
        fCutR10->Close();

        char cutfile_locR11[256];
        sprintf(cutfile_locR11,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring11.root");
        TFile* fCutR11 = new TFile(cutfile_locR11, "read");
        Ring11_cut = (TCutG*)fCutR11->Get("CUTG");
        fCutR11->Close();

        char cutfile_locR12[256];
        sprintf(cutfile_locR12,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring12.root");
        TFile* fCutR12 = new TFile(cutfile_locR12, "read");
        Ring12_cut = (TCutG*)fCutR12->Get("CUTG");
        fCutR12->Close();

        char cutfile_locR13[256];
        sprintf(cutfile_locR13,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring13.root");
        TFile* fCutR13 = new TFile(cutfile_locR13, "read");
        Ring13_cut = (TCutG*)fCutR13->Get("CUTG");
        fCutR13->Close();

        char cutfile_locR14[256];
        sprintf(cutfile_locR14,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring14.root");
        TFile* fCutR14 = new TFile(cutfile_locR14, "read");
        Ring14_cut = (TCutG*)fCutR14->Get("CUTG");
        fCutR14->Close();

        char cutfile_locR15[256];
        sprintf(cutfile_locR15,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring15.root");
        TFile* fCutR15 = new TFile(cutfile_locR15, "read");
        Ring15_cut = (TCutG*)fCutR15->Get("CUTG");
        fCutR15->Close();

        char cutfile_locR16[256];
        sprintf(cutfile_locR16,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring16.root");
        TFile* fCutR16 = new TFile(cutfile_locR16, "read");
        Ring16_cut = (TCutG*)fCutR16->Get("CUTG");
        fCutR16->Close();

        char cutfile_locR17[256];
        sprintf(cutfile_locR17,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring17.root");
        TFile* fCutR17 = new TFile(cutfile_locR17, "read");
        Ring17_cut = (TCutG*)fCutR17->Get("CUTG");
        fCutR17->Close();

        char cutfile_locR18[256];
        sprintf(cutfile_locR18,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring18.root");
        TFile* fCutR18 = new TFile(cutfile_locR18, "read");
        Ring18_cut = (TCutG*)fCutR18->Get("CUTG");
        fCutR18->Close();

        char cutfile_locR19[256];
        sprintf(cutfile_locR19,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring19.root");
        TFile* fCutR19 = new TFile(cutfile_locR19, "read");
        Ring19_cut = (TCutG*)fCutR19->Get("CUTG");
        fCutR19->Close();

        char cutfile_locR20[256];
        sprintf(cutfile_locR20,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring20.root");
        TFile* fCutR20 = new TFile(cutfile_locR20, "read");
        Ring20_cut = (TCutG*)fCutR20->Get("CUTG");
        fCutR20->Close();

        char cutfile_locR21[256];
        sprintf(cutfile_locR21,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring21.root");
        TFile* fCutR21 = new TFile(cutfile_locR21, "read");
        Ring21_cut = (TCutG*)fCutR21->Get("CUTG");
        fCutR21->Close();

        char cutfile_locR22[256];
        sprintf(cutfile_locR22,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring22.root");
        TFile* fCutR22 = new TFile(cutfile_locR22, "read");
        Ring22_cut = (TCutG*)fCutR22->Get("CUTG");
        fCutR22->Close();

        char cutfile_locR23[256];
        sprintf(cutfile_locR23,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut_Ti_ring23.root");
        TFile* fCutR23 = new TFile(cutfile_locR23, "read");
        Ring23_cut = (TCutG*)fCutR23->Get("CUTG");
        fCutR23->Close();

        RingCutVect[0] = Ring7_cut;
        RingCutVect[1] = nullptr;
        RingCutVect[2] = Ring9_cut;
        RingCutVect[3] = Ring10_cut;
        RingCutVect[4] = Ring11_cut;
        RingCutVect[5] = Ring12_cut;
        RingCutVect[6] = Ring13_cut;
        RingCutVect[7] = Ring14_cut;
        RingCutVect[8] = Ring15_cut;
        RingCutVect[9] = Ring16_cut;
        RingCutVect[10] = Ring17_cut;
        RingCutVect[11] = Ring18_cut;
        RingCutVect[12] = Ring19_cut;
        RingCutVect[13] = Ring20_cut;
        RingCutVect[14] = Ring21_cut;
        RingCutVect[15] = Ring22_cut;
        RingCutVect[16] = Ring23_cut;




        // Construct arrays of PID cuts sectorwise
        
        // 200Hg+Sn (Sn locus)
        char cutfileSnSect2[256];
        sprintf(cutfileSnSect2,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect2-Sn.root");
        TFile* fCutSnSect2 = new TFile(cutfileSnSect2, "read");
        SnSect2Cut = (TCutG*)fCutSnSect2->Get("CUTG");
        fCutSnSect2->Close();
        
        char cutfileSnSect3[256];
        sprintf(cutfileSnSect3,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect3-Sn.root");
        TFile* fCutSnSect3 = new TFile(cutfileSnSect3, "read");
        SnSect3Cut = (TCutG*)fCutSnSect3->Get("CUTG");
        fCutSnSect3->Close();
        
        char cutfileSnSect4[256];
        sprintf(cutfileSnSect4,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect4-Sn.root");
        TFile* fCutSnSect4 = new TFile(cutfileSnSect4, "read");
        SnSect4Cut = (TCutG*)fCutSnSect4->Get("CUTG");
        fCutSnSect4->Close();
        
        char cutfileSnSect5[256];
        sprintf(cutfileSnSect5,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect5-Sn.root");
        TFile* fCutSnSect5 = new TFile(cutfileSnSect5, "read");
        SnSect5Cut = (TCutG*)fCutSnSect5->Get("CUTG");
        fCutSnSect5->Close();
        
        char cutfileSnSect6[256];
        sprintf(cutfileSnSect6,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect6-Sn.root");
        TFile* fCutSnSect6 = new TFile(cutfileSnSect6, "read");
        SnSect6Cut = (TCutG*)fCutSnSect6->Get("CUTG");
        fCutSnSect6->Close();
        
        char cutfileSnSect7[256];
        sprintf(cutfileSnSect7,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect7-Sn.root");
        TFile* fCutSnSect7 = new TFile(cutfileSnSect7, "read");
        SnSect7Cut = (TCutG*)fCutSnSect7->Get("CUTG");
        fCutSnSect7->Close();
        
        char cutfileSnSect8[256];
        sprintf(cutfileSnSect8,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect8-Sn.root");
        TFile* fCutSnSect8 = new TFile(cutfileSnSect8, "read");
        SnSect8Cut = (TCutG*)fCutSnSect8->Get("CUTG");
        fCutSnSect8->Close();
        
        char cutfileSnSect9[256];
        sprintf(cutfileSnSect9,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect9-Sn.root");
        TFile* fCutSnSect9 = new TFile(cutfileSnSect9, "read");
        SnSect9Cut = (TCutG*)fCutSnSect9->Get("CUTG");
        fCutSnSect9->Close();
        
        char cutfileSnSect10[256];
        sprintf(cutfileSnSect10,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect10-Sn.root");
        TFile* fCutSnSect10 = new TFile(cutfileSnSect10, "read");
        SnSect10Cut = (TCutG*)fCutSnSect10->Get("CUTG");
        fCutSnSect10->Close();
        
        char cutfileSnSect11[256];
        sprintf(cutfileSnSect11,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect11-Sn.root");
        TFile* fCutSnSect11 = new TFile(cutfileSnSect11, "read");
        SnSect11Cut = (TCutG*)fCutSnSect11->Get("CUTG");
        fCutSnSect11->Close();
        
        char cutfileSnSect12[256];
        sprintf(cutfileSnSect12,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect12-Sn.root");
        TFile* fCutSnSect12 = new TFile(cutfileSnSect12, "read");
        SnSect12Cut = (TCutG*)fCutSnSect12->Get("CUTG");
        fCutSnSect12->Close();
        
        char cutfileSnSect13[256];
        sprintf(cutfileSnSect13,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect13-Sn.root");
        TFile* fCutSnSect13 = new TFile(cutfileSnSect13, "read");
        SnSect13Cut = (TCutG*)fCutSnSect13->Get("CUTG");
        fCutSnSect13->Close();
        
        char cutfileSnSect14[256];
        sprintf(cutfileSnSect14,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect14-Sn.root");
        TFile* fCutSnSect14 = new TFile(cutfileSnSect14, "read");
        SnSect14Cut = (TCutG*)fCutSnSect14->Get("CUTG");
        fCutSnSect14->Close();
        
        char cutfileSnSect15[256];
        sprintf(cutfileSnSect15,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect15-Sn.root");
        TFile* fCutSnSect15 = new TFile(cutfileSnSect15, "read");
        SnSect15Cut = (TCutG*)fCutSnSect15->Get("CUTG");
        fCutSnSect15->Close();
        
        char cutfileSnSect19[256];
        sprintf(cutfileSnSect19,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect19-Sn.root");
        TFile* fCutSnSect19 = new TFile(cutfileSnSect19, "read");
        SnSect19Cut = (TCutG*)fCutSnSect19->Get("CUTG");
        fCutSnSect19->Close();
        
        char cutfileSnSect20[256];
        sprintf(cutfileSnSect20,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect20-Sn.root");
        TFile* fCutSnSect20 = new TFile(cutfileSnSect20, "read");
        SnSect20Cut = (TCutG*)fCutSnSect20->Get("CUTG");
        fCutSnSect20->Close();
        
        char cutfileSnSect21[256];
        sprintf(cutfileSnSect21,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect21-Sn.root");
        TFile* fCutSnSect21 = new TFile(cutfileSnSect21, "read");
        SnSect21Cut = (TCutG*)fCutSnSect21->Get("CUTG");
        fCutSnSect21->Close();
        
        char cutfileSnSect22[256];
        sprintf(cutfileSnSect22,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect22-Sn.root");
        TFile* fCutSnSect22 = new TFile(cutfileSnSect22, "read");
        SnSect22Cut = (TCutG*)fCutSnSect22->Get("CUTG");
        fCutSnSect22->Close();
        
        char cutfileSnSect23[256];
        sprintf(cutfileSnSect23,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect23-Sn.root");
        TFile* fCutSnSect23 = new TFile(cutfileSnSect23, "read");
        SnSect23Cut = (TCutG*)fCutSnSect23->Get("CUTG");
        fCutSnSect23->Close();
        
        char cutfileSnSect24[256];
        sprintf(cutfileSnSect24,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect24-Sn.root");
        TFile* fCutSnSect24 = new TFile(cutfileSnSect24, "read");
        SnSect24Cut = (TCutG*)fCutSnSect24->Get("CUTG");
        fCutSnSect24->Close();
        
        char cutfileSnSect25[256];
        sprintf(cutfileSnSect25,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect25-Sn.root");
        TFile* fCutSnSect25 = new TFile(cutfileSnSect25, "read");
        SnSect25Cut = (TCutG*)fCutSnSect25->Get("CUTG");
        fCutSnSect25->Close();
        
        char cutfileSnSect26[256];
        sprintf(cutfileSnSect26,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect26-Sn.root");
        TFile* fCutSnSect26 = new TFile(cutfileSnSect26, "read");
        SnSect26Cut = (TCutG*)fCutSnSect26->Get("CUTG");
        fCutSnSect26->Close();
        
        char cutfileSnSect27[256];
        sprintf(cutfileSnSect27,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect27-Sn.root");
        TFile* fCutSnSect27 = new TFile(cutfileSnSect27, "read");
        SnSect27Cut = (TCutG*)fCutSnSect27->Get("CUTG");
        fCutSnSect27->Close();
        
        char cutfileSnSect28[256];
        sprintf(cutfileSnSect28,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect28-Sn.root");
        TFile* fCutSnSect28 = new TFile(cutfileSnSect28, "read");
        SnSect28Cut = (TCutG*)fCutSnSect28->Get("CUTG");
        fCutSnSect28->Close();
        
        char cutfileSnSect29[256];
        sprintf(cutfileSnSect29,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect29-Sn.root");
        TFile* fCutSnSect29 = new TFile(cutfileSnSect29, "read");
        SnSect29Cut = (TCutG*)fCutSnSect29->Get("CUTG");
        fCutSnSect29->Close();
        
        char cutfileSnSect30[256];
        sprintf(cutfileSnSect30,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect30-Sn.root");
        TFile* fCutSnSect30 = new TFile(cutfileSnSect30, "read");
        SnSect30Cut = (TCutG*)fCutSnSect30->Get("CUTG");
        fCutSnSect30->Close();
        
        char cutfileSnSect31[256];
        sprintf(cutfileSnSect31,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect31-Sn.root");
        TFile* fCutSnSect31 = new TFile(cutfileSnSect31, "read");
        SnSect31Cut = (TCutG*)fCutSnSect31->Get("CUTG");
        fCutSnSect31->Close();

        // Fill array
        SectPIDSnCuts[0] = nullptr;
        SectPIDSnCuts[1] = nullptr;
        SectPIDSnCuts[2] = SnSect2Cut;
        SectPIDSnCuts[3] = SnSect3Cut;
        SectPIDSnCuts[4] = SnSect4Cut;
        SectPIDSnCuts[5] = SnSect5Cut;
        SectPIDSnCuts[6] = SnSect6Cut;
        SectPIDSnCuts[7] = SnSect7Cut;
        SectPIDSnCuts[8] = SnSect8Cut;
        SectPIDSnCuts[9] = SnSect9Cut;
        SectPIDSnCuts[10] = SnSect10Cut;
        SectPIDSnCuts[11] = SnSect11Cut;
        SectPIDSnCuts[12] = SnSect12Cut;
        SectPIDSnCuts[13] = SnSect13Cut;
        SectPIDSnCuts[14] = SnSect14Cut;
        SectPIDSnCuts[15] = SnSect15Cut;
        SectPIDSnCuts[16] = nullptr; // Broken sector 16
        SectPIDSnCuts[17] = nullptr; // 17
        SectPIDSnCuts[18] = nullptr; // 18
        SectPIDSnCuts[19] = SnSect19Cut;
        SectPIDSnCuts[20] = SnSect20Cut;
        SectPIDSnCuts[21] = SnSect21Cut;
        SectPIDSnCuts[22] = SnSect22Cut;
        SectPIDSnCuts[23] = SnSect23Cut;
        SectPIDSnCuts[24] = SnSect24Cut;
        SectPIDSnCuts[25] = SnSect25Cut;
        SectPIDSnCuts[26] = SnSect26Cut;
        SectPIDSnCuts[27] = SnSect27Cut;
        SectPIDSnCuts[28] = SnSect28Cut;
        SectPIDSnCuts[29] = SnSect29Cut;
        SectPIDSnCuts[30] = SnSect30Cut;
        SectPIDSnCuts[31] = SnSect31Cut;

        // 200Hg+Ti (Ti locus)
        char cutfileTiSect2[256];
        sprintf(cutfileTiSect2,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect2-Ti.root");
        TFile* fCutTiSect2 = new TFile(cutfileTiSect2, "read");
        TiSect2Cut = (TCutG*)fCutTiSect2->Get("CUTG");
        fCutTiSect2->Close();
        
        char cutfileTiSect3[256];
        sprintf(cutfileTiSect3,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect3-Ti.root");
        TFile* fCutTiSect3 = new TFile(cutfileTiSect3, "read");
        TiSect3Cut = (TCutG*)fCutTiSect3->Get("CUTG");
        fCutTiSect3->Close();
        
        char cutfileTiSect4[256];
        sprintf(cutfileTiSect4,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect4-Ti.root");
        TFile* fCutTiSect4 = new TFile(cutfileTiSect4, "read");
        TiSect4Cut = (TCutG*)fCutTiSect4->Get("CUTG");
        fCutTiSect4->Close();
        
        char cutfileTiSect5[256];
        sprintf(cutfileTiSect5,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect5-Ti.root");
        TFile* fCutTiSect5 = new TFile(cutfileTiSect5, "read");
        TiSect5Cut = (TCutG*)fCutTiSect5->Get("CUTG");
        fCutTiSect5->Close();
        
        char cutfileTiSect6[256];
        sprintf(cutfileTiSect6,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect6-Ti.root");
        TFile* fCutTiSect6 = new TFile(cutfileTiSect6, "read");
        TiSect6Cut = (TCutG*)fCutTiSect6->Get("CUTG");
        fCutTiSect6->Close();
        
        char cutfileTiSect7[256];
        sprintf(cutfileTiSect7,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect7-Ti.root");
        TFile* fCutTiSect7 = new TFile(cutfileTiSect7, "read");
        TiSect7Cut = (TCutG*)fCutTiSect7->Get("CUTG");
        fCutTiSect7->Close();
        
        char cutfileTiSect8[256];
        sprintf(cutfileTiSect8,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect8-Ti.root");
        TFile* fCutTiSect8 = new TFile(cutfileTiSect8, "read");
        TiSect8Cut = (TCutG*)fCutTiSect8->Get("CUTG");
        fCutTiSect8->Close();
        
        char cutfileTiSect9[256];
        sprintf(cutfileTiSect9,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect9-Ti.root");
        TFile* fCutTiSect9 = new TFile(cutfileTiSect9, "read");
        TiSect9Cut = (TCutG*)fCutTiSect9->Get("CUTG");
        fCutTiSect9->Close();
        
        char cutfileTiSect10[256];
        sprintf(cutfileTiSect10,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect10-Ti.root");
        TFile* fCutTiSect10 = new TFile(cutfileTiSect10, "read");
        TiSect10Cut = (TCutG*)fCutTiSect10->Get("CUTG");
        fCutTiSect10->Close();
        
        char cutfileTiSect11[256];
        sprintf(cutfileTiSect11,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect11-Ti.root");
        TFile* fCutTiSect11 = new TFile(cutfileTiSect11, "read");
        TiSect11Cut = (TCutG*)fCutTiSect11->Get("CUTG");
        fCutTiSect11->Close();
        
        char cutfileTiSect12[256];
        sprintf(cutfileTiSect12,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect12-Ti.root");
        TFile* fCutTiSect12 = new TFile(cutfileTiSect12, "read");
        TiSect12Cut = (TCutG*)fCutTiSect12->Get("CUTG");
        fCutTiSect12->Close();
        
        char cutfileTiSect13[256];
        sprintf(cutfileTiSect13,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect13-Ti.root");
        TFile* fCutTiSect13 = new TFile(cutfileTiSect13, "read");
        TiSect13Cut = (TCutG*)fCutTiSect13->Get("CUTG");
        fCutTiSect13->Close();
        
        char cutfileTiSect14[256];
        sprintf(cutfileTiSect14,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect14-Ti.root");
        TFile* fCutTiSect14 = new TFile(cutfileTiSect14, "read");
        TiSect14Cut = (TCutG*)fCutTiSect14->Get("CUTG");
        fCutTiSect14->Close();
        
        char cutfileTiSect15[256];
        sprintf(cutfileTiSect15,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect15-Ti.root");
        TFile* fCutTiSect15 = new TFile(cutfileTiSect15, "read");
        TiSect15Cut = (TCutG*)fCutTiSect15->Get("CUTG");
        fCutTiSect15->Close();
        
        char cutfileTiSect19[256];
        sprintf(cutfileTiSect19,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect19-Ti.root");
        TFile* fCutTiSect19 = new TFile(cutfileTiSect19, "read");
        TiSect19Cut = (TCutG*)fCutTiSect19->Get("CUTG");
        fCutTiSect19->Close();
        
        char cutfileTiSect20[256];
        sprintf(cutfileTiSect20,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect20-Ti.root");
        TFile* fCutTiSect20 = new TFile(cutfileTiSect20, "read");
        TiSect20Cut = (TCutG*)fCutTiSect20->Get("CUTG");
        fCutTiSect20->Close();
        
        char cutfileTiSect21[256];
        sprintf(cutfileTiSect21,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect21-Ti.root");
        TFile* fCutTiSect21 = new TFile(cutfileTiSect21, "read");
        TiSect21Cut = (TCutG*)fCutTiSect21->Get("CUTG");
        fCutTiSect21->Close();
        
        char cutfileTiSect22[256];
        sprintf(cutfileTiSect22,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect22-Ti.root");
        TFile* fCutTiSect22 = new TFile(cutfileTiSect22, "read");
        TiSect22Cut = (TCutG*)fCutTiSect22->Get("CUTG");
        fCutTiSect22->Close();
        
        char cutfileTiSect23[256];
        sprintf(cutfileTiSect23,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect23-Ti.root");
        TFile* fCutTiSect23 = new TFile(cutfileTiSect23, "read");
        TiSect23Cut = (TCutG*)fCutTiSect23->Get("CUTG");
        fCutTiSect23->Close();
        
        char cutfileTiSect24[256];
        sprintf(cutfileTiSect24,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect24-Ti.root");
        TFile* fCutTiSect24 = new TFile(cutfileTiSect24, "read");
        TiSect24Cut = (TCutG*)fCutTiSect24->Get("CUTG");
        fCutTiSect24->Close();
        
        char cutfileTiSect25[256];
        sprintf(cutfileTiSect25,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect25-Ti.root");
        TFile* fCutTiSect25 = new TFile(cutfileTiSect25, "read");
        TiSect25Cut = (TCutG*)fCutTiSect25->Get("CUTG");
        fCutTiSect25->Close();
        
        char cutfileTiSect26[256];
        sprintf(cutfileTiSect26,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect26-Ti.root");
        TFile* fCutTiSect26 = new TFile(cutfileTiSect26, "read");
        TiSect26Cut = (TCutG*)fCutTiSect26->Get("CUTG");
        fCutTiSect26->Close();
        
        char cutfileTiSect27[256];
        sprintf(cutfileTiSect27,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect27-Ti.root");
        TFile* fCutTiSect27 = new TFile(cutfileTiSect27, "read");
        TiSect27Cut = (TCutG*)fCutTiSect27->Get("CUTG");
        fCutTiSect27->Close();
        
        char cutfileTiSect28[256];
        sprintf(cutfileTiSect28,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect28-Ti.root");
        TFile* fCutTiSect28 = new TFile(cutfileTiSect28, "read");
        TiSect28Cut = (TCutG*)fCutTiSect28->Get("CUTG");
        fCutTiSect28->Close();
        
        char cutfileTiSect29[256];
        sprintf(cutfileTiSect29,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect29-Ti.root");
        TFile* fCutTiSect29 = new TFile(cutfileTiSect29, "read");
        TiSect29Cut = (TCutG*)fCutTiSect29->Get("CUTG");
        fCutTiSect29->Close();
        
        char cutfileTiSect30[256];
        sprintf(cutfileTiSect30,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect30-Ti.root");
        TFile* fCutTiSect30 = new TFile(cutfileTiSect30, "read");
        TiSect30Cut = (TCutG*)fCutTiSect30->Get("CUTG");
        fCutTiSect30->Close();
        
        char cutfileTiSect31[256];
        sprintf(cutfileTiSect31,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect31-Ti.root");
        TFile* fCutTiSect31 = new TFile(cutfileTiSect31, "read");
        TiSect31Cut = (TCutG*)fCutTiSect31->Get("CUTG");
        fCutTiSect31->Close();

        // Fill array
        SectPIDTiCuts[0] = nullptr;
        SectPIDTiCuts[1] = nullptr;
        SectPIDTiCuts[2] = TiSect2Cut;
        SectPIDTiCuts[3] = TiSect3Cut;
        SectPIDTiCuts[4] = TiSect4Cut;
        SectPIDTiCuts[5] = TiSect5Cut;
        SectPIDTiCuts[6] = TiSect6Cut;
        SectPIDTiCuts[7] = TiSect7Cut;
        SectPIDTiCuts[8] = TiSect8Cut;
        SectPIDTiCuts[9] = TiSect9Cut;
        SectPIDTiCuts[10] = TiSect10Cut;
        SectPIDTiCuts[11] = TiSect11Cut;
        SectPIDTiCuts[12] = TiSect12Cut;
        SectPIDTiCuts[13] = TiSect13Cut;
        SectPIDTiCuts[14] = TiSect14Cut;
        SectPIDTiCuts[15] = TiSect15Cut;
        SectPIDTiCuts[16] = nullptr; // Broken sector 16
        SectPIDTiCuts[17] = nullptr; // 17
        SectPIDTiCuts[18] = nullptr; // 18
        SectPIDTiCuts[19] = TiSect19Cut;
        SectPIDTiCuts[20] = TiSect20Cut;
        SectPIDTiCuts[21] = TiSect21Cut;
        SectPIDTiCuts[22] = TiSect22Cut;
        SectPIDTiCuts[23] = TiSect23Cut;
        SectPIDTiCuts[24] = TiSect24Cut;
        SectPIDTiCuts[25] = TiSect25Cut;
        SectPIDTiCuts[26] = TiSect26Cut;
        SectPIDTiCuts[27] = TiSect27Cut;
        SectPIDTiCuts[28] = TiSect28Cut;
        SectPIDTiCuts[29] = TiSect29Cut;
        SectPIDTiCuts[30] = TiSect30Cut;
        SectPIDTiCuts[31] = TiSect31Cut;


        // 200Hg+Sn (Hg locus)
        
        char cutfileHgSect2[256];
        sprintf(cutfileHgSect2,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect2-Hg.root");
        TFile* fCutHgSect2 = new TFile(cutfileHgSect2, "read");
        HgSect2Cut = (TCutG*)fCutHgSect2->Get("CUTG");
        fCutHgSect2->Close();
        
        char cutfileHgSect3[256];
        sprintf(cutfileHgSect3,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect3-Hg.root");
        TFile* fCutHgSect3 = new TFile(cutfileHgSect3, "read");
        HgSect3Cut = (TCutG*)fCutHgSect3->Get("CUTG");
        fCutHgSect3->Close();
        
        char cutfileHgSect4[256];
        sprintf(cutfileHgSect4,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect4-Hg.root");
        TFile* fCutHgSect4 = new TFile(cutfileHgSect4, "read");
        HgSect4Cut = (TCutG*)fCutHgSect4->Get("CUTG");
        fCutHgSect4->Close();
        
        char cutfileHgSect5[256];
        sprintf(cutfileHgSect5,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect5-Hg.root");
        TFile* fCutHgSect5 = new TFile(cutfileHgSect5, "read");
        HgSect5Cut = (TCutG*)fCutHgSect5->Get("CUTG");
        fCutHgSect5->Close();
        
        char cutfileHgSect6[256];
        sprintf(cutfileHgSect6,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect6-Hg.root");
        TFile* fCutHgSect6 = new TFile(cutfileHgSect6, "read");
        HgSect6Cut = (TCutG*)fCutHgSect6->Get("CUTG");
        fCutHgSect6->Close();
        
        char cutfileHgSect7[256];
        sprintf(cutfileHgSect7,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect7-Hg.root");
        TFile* fCutHgSect7 = new TFile(cutfileHgSect7, "read");
        HgSect7Cut = (TCutG*)fCutHgSect7->Get("CUTG");
        fCutHgSect7->Close();
        
        char cutfileHgSect8[256];
        sprintf(cutfileHgSect8,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect8-Hg.root");
        TFile* fCutHgSect8 = new TFile(cutfileHgSect8, "read");
        HgSect8Cut = (TCutG*)fCutHgSect8->Get("CUTG");
        fCutHgSect8->Close();
        
        char cutfileHgSect9[256];
        sprintf(cutfileHgSect9,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect9-Hg.root");
        TFile* fCutHgSect9 = new TFile(cutfileHgSect9, "read");
        HgSect9Cut = (TCutG*)fCutHgSect9->Get("CUTG");
        fCutHgSect9->Close();
        
        char cutfileHgSect10[256];
        sprintf(cutfileHgSect10,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect10-Hg.root");
        TFile* fCutHgSect10 = new TFile(cutfileHgSect10, "read");
        HgSect10Cut = (TCutG*)fCutHgSect10->Get("CUTG");
        fCutHgSect10->Close();
        
        char cutfileHgSect11[256];
        sprintf(cutfileHgSect11,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect11-Hg.root");
        TFile* fCutHgSect11 = new TFile(cutfileHgSect11, "read");
        HgSect11Cut = (TCutG*)fCutHgSect11->Get("CUTG");
        fCutHgSect11->Close();
        
        char cutfileHgSect12[256];
        sprintf(cutfileHgSect12,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect12-Hg.root");
        TFile* fCutHgSect12 = new TFile(cutfileHgSect12, "read");
        HgSect12Cut = (TCutG*)fCutHgSect12->Get("CUTG");
        fCutHgSect12->Close();
        
        char cutfileHgSect13[256];
        sprintf(cutfileHgSect13,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect13-Hg.root");
        TFile* fCutHgSect13 = new TFile(cutfileHgSect13, "read");
        HgSect13Cut = (TCutG*)fCutHgSect13->Get("CUTG");
        fCutHgSect13->Close();
        
        char cutfileHgSect14[256];
        sprintf(cutfileHgSect14,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect14-Hg.root");
        TFile* fCutHgSect14 = new TFile(cutfileHgSect14, "read");
        HgSect14Cut = (TCutG*)fCutHgSect14->Get("CUTG");
        fCutHgSect14->Close();
        
        char cutfileHgSect15[256];
        sprintf(cutfileHgSect15,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect15-Hg.root");
        TFile* fCutHgSect15 = new TFile(cutfileHgSect15, "read");
        HgSect15Cut = (TCutG*)fCutHgSect15->Get("CUTG");
        fCutHgSect15->Close();
        
        char cutfileHgSect19[256];
        sprintf(cutfileHgSect19,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect19-Hg.root");
        TFile* fCutHgSect19 = new TFile(cutfileHgSect19, "read");
        HgSect19Cut = (TCutG*)fCutHgSect19->Get("CUTG");
        fCutHgSect19->Close();
        
        char cutfileHgSect20[256];
        sprintf(cutfileHgSect20,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect20-Hg.root");
        TFile* fCutHgSect20 = new TFile(cutfileHgSect20, "read");
        HgSect20Cut = (TCutG*)fCutHgSect20->Get("CUTG");
        fCutHgSect20->Close();
        
        char cutfileHgSect21[256];
        sprintf(cutfileHgSect21,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect21-Hg.root");
        TFile* fCutHgSect21 = new TFile(cutfileHgSect21, "read");
        HgSect21Cut = (TCutG*)fCutHgSect21->Get("CUTG");
        fCutHgSect21->Close();
        
        char cutfileHgSect22[256];
        sprintf(cutfileHgSect22,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect22-Hg.root");
        TFile* fCutHgSect22 = new TFile(cutfileHgSect22, "read");
        HgSect22Cut = (TCutG*)fCutHgSect22->Get("CUTG");
        fCutHgSect22->Close();
        
        char cutfileHgSect23[256];
        sprintf(cutfileHgSect23,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect23-Hg.root");
        TFile* fCutHgSect23 = new TFile(cutfileHgSect23, "read");
        HgSect23Cut = (TCutG*)fCutHgSect23->Get("CUTG");
        fCutHgSect23->Close();
        
        char cutfileHgSect24[256];
        sprintf(cutfileHgSect24,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect24-Hg.root");
        TFile* fCutHgSect24 = new TFile(cutfileHgSect24, "read");
        HgSect24Cut = (TCutG*)fCutHgSect24->Get("CUTG");
        fCutHgSect24->Close();
        
        char cutfileHgSect25[256];
        sprintf(cutfileHgSect25,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect25-Hg.root");
        TFile* fCutHgSect25 = new TFile(cutfileHgSect25, "read");
        HgSect25Cut = (TCutG*)fCutHgSect25->Get("CUTG");
        fCutHgSect25->Close();
        
        char cutfileHgSect26[256];
        sprintf(cutfileHgSect26,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect26-Hg.root");
        TFile* fCutHgSect26 = new TFile(cutfileHgSect26, "read");
        HgSect26Cut = (TCutG*)fCutHgSect26->Get("CUTG");
        fCutHgSect26->Close();
        
        char cutfileHgSect27[256];
        sprintf(cutfileHgSect27,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect27-Hg.root");
        TFile* fCutHgSect27 = new TFile(cutfileHgSect27, "read");
        HgSect27Cut = (TCutG*)fCutHgSect27->Get("CUTG");
        fCutHgSect27->Close();
        
        char cutfileHgSect28[256];
        sprintf(cutfileHgSect28,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect28-Hg.root");
        TFile* fCutHgSect28 = new TFile(cutfileHgSect28, "read");
        HgSect28Cut = (TCutG*)fCutHgSect28->Get("CUTG");
        fCutHgSect28->Close();
        
        char cutfileHgSect29[256];
        sprintf(cutfileHgSect29,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect29-Hg.root");
        TFile* fCutHgSect29 = new TFile(cutfileHgSect29, "read");
        HgSect29Cut = (TCutG*)fCutHgSect29->Get("CUTG");
        fCutHgSect29->Close();
        
        char cutfileHgSect30[256];
        sprintf(cutfileHgSect30,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect30-Hg.root");
        TFile* fCutHgSect30 = new TFile(cutfileHgSect30, "read");
        HgSect30Cut = (TCutG*)fCutHgSect30->Get("CUTG");
        fCutHgSect30->Close();
        
        char cutfileHgSect31[256];
        sprintf(cutfileHgSect31,"/media/gw00431/T7/phd/anlDec23/GEBSort-200Hg-2026/cuts/GCut-Sect31-Hg.root");
        TFile* fCutHgSect31 = new TFile(cutfileHgSect31, "read");
        HgSect31Cut = (TCutG*)fCutHgSect31->Get("CUTG");
        fCutHgSect31->Close();

        // Fill array
        SectPIDHgCuts[0] = nullptr;
        SectPIDHgCuts[1] = nullptr;
        SectPIDHgCuts[2] = HgSect2Cut;
        SectPIDHgCuts[3] = HgSect3Cut;
        SectPIDHgCuts[4] = HgSect4Cut;
        SectPIDHgCuts[5] = HgSect5Cut;
        SectPIDHgCuts[6] = HgSect6Cut;
        SectPIDHgCuts[7] = HgSect7Cut;
        SectPIDHgCuts[8] = HgSect8Cut;
        SectPIDHgCuts[9] = HgSect9Cut;
        SectPIDHgCuts[10] = HgSect10Cut;
        SectPIDHgCuts[11] = HgSect11Cut;
        SectPIDHgCuts[12] = HgSect12Cut;
        SectPIDHgCuts[13] = HgSect13Cut;
        SectPIDHgCuts[14] = HgSect14Cut;
        SectPIDHgCuts[15] = HgSect15Cut;
        SectPIDHgCuts[16] = nullptr; // Broken sector 16
        SectPIDHgCuts[17] = nullptr; // 17
        SectPIDHgCuts[18] = nullptr; // 18
        SectPIDHgCuts[19] = HgSect19Cut;
        SectPIDHgCuts[20] = HgSect20Cut;
        SectPIDHgCuts[21] = HgSect21Cut;
        SectPIDHgCuts[22] = HgSect22Cut;
        SectPIDHgCuts[23] = HgSect23Cut;
        SectPIDHgCuts[24] = HgSect24Cut;
        SectPIDHgCuts[25] = HgSect25Cut;
        SectPIDHgCuts[26] = HgSect26Cut;
        SectPIDHgCuts[27] = HgSect27Cut;
        SectPIDHgCuts[28] = HgSect28Cut;
        SectPIDHgCuts[29] = HgSect29Cut;
        SectPIDHgCuts[30] = HgSect30Cut;
        SectPIDHgCuts[31] = HgSect31Cut;

    #endif


    //******************\\
    // MAP FILE map.dat \\
    //******************\\

    char str[STRLEN];
    int i1, i2, i7, i8;
    FILE *fp;
    for (i = 0; i < NCHANNELS; i++){
        tlkup[i] = NOTHING;
        tid[i] = NOTHING;
    };


    printf ("MAPPING H\n");
    fp = fopen ("./map_at.dat", "r");
    //fp = fopen ("./map_gsfma333.dat", "r");
    // fp = fopen ("./map_LBNL_final4.dat", "r");
    if (fp == NULL){
        printf ("need a map file to run\n");
        printf ("do - g++ mkMap_LBNL.c -o mkMap_LBNL; ./mkMap_LBNL > map_LBNL.dat\n");
        exit (1);
    };

    printf ("\nmapping H\n");
    i2 = fscanf (fp, "\n%i %i %i %s", &i1, &i7, &i8, str);
    printf ("%i %i %i %s\n", i1, i7, i8, str);
    while (i2 == 4){
        tlkup[i1] = i7;
        tid[i1] = i8;
        i2 = fscanf (fp, "\n%i %i %i %s", &i1, &i7, &i8, str);
        printf ("%i %i %i %s\n", i1, i7, i8, str);
    };
    fclose (fp);

    Pars.wlist = gDirectory->GetList ();
    Pars.wlist->Print ();



    #endif

    //trf = fopen("pucm_traces.txt","w"); 
    //if (trf==NULL) (printf("TRACE FILE DOES NOT OPEN\n")); 

    // -------------------
    // (4.7) load_ranges()
    // -------------------
    load_ranges ();

    for (i = 0; i < 161; i++)
        d_fr_basesample_av[i] = 0;
    for (i = 0; i < 161; i++)
        d_fr_basesample_first[i] = 1;

};
/* ----------------------------------------------------------------- */

/* ----------------------------------------------------------------- */
// (5) Firmware
int DFMAEvDecompose_v3 (unsigned int *ev, int len, DFMAEVENT *DFMAEvent)
{
    /* firmware circa Sept 2014 */

    // (5.1) Declarations
    int i, k, i1;
    unsigned int ui0 = 0, ui1 = 0, ui2 = 0;
    unsigned int PRE_RISE_SUM = 0, POST_RISE_SUM = 0;
    int rawE;
    unsigned int t1 = 0, t2 = 0, t3 = 0, t4 = 0;
    unsigned long long int ulli1;

    if (Pars.CurEvNo <= Pars.NumToPrint){
        printf ("entered DFMAEvDecompose_v3:\n");
        printf ("\nmapping\n");


        for (i = 2010; i < 2020; i++){
            printf ("lkup %d tid %d\n", tlkup[i], tid[i]);
        };
    }
    
    // ------------------
    // (5.2) Handle bytes
    // ------------------
    i = 0;
    while (i < len){
        /* before 4 3 2 1 */
        /*        | | | | */
        /* after  1 2 3 4 */

        t1 = (*(ev + i) & 0x000000ff) << 24;
        t2 = (*(ev + i) & 0x0000ff00) << 8;
        t3 = (*(ev + i) & 0x00ff0000) >> 8;
        t4 = (*(ev + i) & 0xff000000) >> 24;
        *(ev + i) = t1 + t2 + t3 + t4;
        i++;
    }

    /* debug print */

    if (Pars.CurEvNo <= Pars.NumToPrint){
        printf ("event len=%i (%i bytes) >\n", len, len * sizeof (unsigned int));
        for (i = 0; i < len; i++){
            printf ("%3i[doc: %3i]: %12u, 0x%8.8x; ", i, i + 1, *(ev + i), *(ev + i));
            ui0 = 0x80000000;
            printf ("|");
            for (k = 0; k <= 31; k++){
                if ((*(ev + i) & ui0) == ui0)
                    printf ("1");
                else
                    printf ("0");
                ui0 = ui0 / 2;
                if ((k + 1) % 4 == 0)
                    printf ("|");
            };
            printf ("\n");
        };
    };

    // ------------------------
    // (5.3) Extract IDs, wheel
    // ------------------------
    DFMAEvent->chan_id = (*(ev + 0) & 0x0000000f);
    DFMAEvent->board_id = ((*(ev + 0) >> 4) & 0xfff);
    DFMAEvent->id = DFMAEvent->board_id * 10 + DFMAEvent->chan_id;

    /* store the type and type ID */
    DFMAEvent->tpe = tlkup[DFMAEvent->id];
    DFMAEvent->tid = tid[DFMAEvent->id];

    if (Pars.CurEvNo <= Pars.NumToPrint){
        printf ("chan_id = %i, board_id=%i, id=%i\n", DFMAEvent->chan_id, DFMAEvent->board_id, DFMAEvent->id);
    }

    /* extract wheel */
    DFMAEvent->wheel = (*(ev + 6) & 0xffff0000) >> 16;
    //iwheel=  ( *(ev + 6) & 0xffff0000 ) >> 16;

    // ---------------------------------------------------------
    // (5.4) Pre, post rise sum, rawE -> ehi (digitiser energy)
    // ---------------------------------------------------------
    PRE_RISE_SUM = *(ev + 7) & 0x00ffffff;
    //PRE_RISE_SUM = *(ev + 6) & 0x00ffffff;

    if (Pars.CurEvNo <= Pars.NumToPrint){
        printf ("PRE_RISE_SUM =  0x%8.8x %12i  ", PRE_RISE_SUM, PRE_RISE_SUM);
        ui0 = 0x80000000;
        printf ("|");
        for (k = 0; k <= 31; k++){
            if ((PRE_RISE_SUM & ui0) == ui0)
                printf ("1");
            else
                printf ("0");
            ui0 = ui0 / 2;
            if ((k + 1) % 4 == 0)
                printf ("|");
        };
        printf ("\n");
    };

    ui1 = *(ev + 7) & 0xff000000;
    ui1 >>= 24;
    ui2 = *(ev + 8) & 0x0000ffff;
    ui2 <<= 8;
    POST_RISE_SUM = ui1 + ui2;

    if (Pars.CurEvNo <= Pars.NumToPrint){
        printf ("POST_RISE_SUM = 0x%8.8x %12i  ", POST_RISE_SUM, POST_RISE_SUM);
        ui0 = 0x80000000;
        printf ("|");
        for (k = 0; k <= 31; k++){
            if ((POST_RISE_SUM & ui0) == ui0)
                printf ("1");
            else
                printf ("0");
            ui0 = ui0 / 2;
            if ((k + 1) % 4 == 0)
                printf ("|");
        };
        printf ("\n");
    };

    /* note: POS/PRE_RISE_SUM only have 24 bits */
    /* so making ints of them is not a problem */

    rawE = (int) POST_RISE_SUM - (int) PRE_RISE_SUM;
    DFMAEvent->ehi = rawE / 10;
    if (DFMAEvent->ehi < 0)
        DFMAEvent->ehi = -DFMAEvent->ehi;
    if (Pars.CurEvNo <= Pars.NumToPrint)
        printf ("rawE = 0x%8.8x %i, DFMAEvent->ehi= %i\n", rawE, rawE, DFMAEvent->ehi);
    
    // ----------------------------
    // (5.5) Extract LED Time Stamp
    // ----------------------------
    DFMAEvent->LEDts = 0;
    DFMAEvent->LEDts = (unsigned long long int) *(ev + 1);
    ulli1 = (unsigned long long int) (*(ev + 2) & 0x0000ffff);
    ulli1 = (ulli1 << 32);
    DFMAEvent->LEDts += ulli1;

    /* extract pulse shap parameters 7/15/2016 assuming Event Type = 4 */

    /*
        m2_begin_sample = *(ev + 10) & 0x00003fff;
        m2last_end_sample = *(ev + 9) & 0x00003fff;

        m2last_begin_sample = ( *(ev + 10) & 0x3fff0000 ) >> 16;

        m1_begin_sample = *(ev + 11) & 0x00003fff;
        m1_end_sample = ( *(ev + 11) & 0x3fff0000 ) >> 16;
    */

    DFMAEvent->header_type = ((*(ev + 2) & 0x000f0000) >> 16);


    // ---------------------------------
    // (5.6) Extract trace, TS, baseline
    // ---------------------------------
    DFMAEvent->traceLen = 0;
    for (i = 0; i < len - HDRLENINTS; i++){
        DFMAEvent->trace[DFMAEvent->traceLen] = (unsigned long long int) (*(ev + 13 + i) & 0x0000ffff);
        //DFMAEvent->trace[DFMAEvent->traceLen] = (short int) (*(ev + 13 + i) & 0x0000ffff);
        DFMAEvent->traceLen++;
        DFMAEvent->trace[DFMAEvent->traceLen] = (unsigned long long int) (*(ev + 13 + i) >> 16 & 0x0000ffff);
        //DFMAEvent->trace[DFMAEvent->traceLen] = (short int) (*(ev + 13 + i) >> 16 & 0x0000ffff);
        DFMAEvent->traceLen++;
    }

    /* DS changes 3/1/2014 */

    /*PARSE*/ unsigned long long int prevTS;
    int baseline, basesample;
    int postrisebeg, postriseend, prerisebeg, preriseend;
    int peaksample;
    int prerisesum;
    int postrisesum;
    int m2_last_beg, m2_last_end;

    // previous TS

    //prevTS = 0;
    // correctoin DS 7/15/2016
    //prevTS = (unsigned long long int) ( *(ev + 3) & 0xffff);
    prevTS = (unsigned long long int) ((*(ev + 3) & 0xffff0000) >> 16);
    ulli1 = (unsigned long long int) (*(ev + 4));
    ulli1 = (ulli1 << 16);
    prevTS += ulli1;

    // baseline

    baseline = (int) (*(ev + 5) & 0xffffff);

    // event type 3
    // m2_last_end

    m2_last_end = (int) (*(ev + 9) & 0x3fff);

    // post rise begin sample
    //postrisebeg = (int) ( *(ev + 10) & 0x3fff);

    // event type 3
    // m2_last_beg

    postrisebeg = (int) (*(ev + 10) & 0x3fff);

    // pre rise begin sample
    prerisebeg = (int) (*(ev + 11) & 0x3fff);

    // post rise end sample
    m2_last_beg = (int) (*(ev + 10) & 0x3fff0000);


    m2_last_beg = m2_last_beg >> 16;

    // pre rise end sample

    preriseend = (int) (*(ev + 11) & 0x3fff0000);

    preriseend = preriseend >> 16;

    // peak sample

    peaksample = (int) (*(ev + 12) & 0x3fff);

    // base sample

    basesample = (int) (*(ev + 12) & 0x3fff0000);

    basesample = basesample >> 16;

    //prerisesum = PRE_RISE_SUM/400;

    // -------------------------
    // (5.7) Populate DFMAEvent
    // -------------------------
    prerisesum = PRE_RISE_SUM;
    postrisesum = POST_RISE_SUM;

    DFMAEvent->baseline = baseline;
    DFMAEvent->m2_last_beg = m2_last_beg;
    DFMAEvent->m2_last_end = m2_last_end;

    DFMAEvent->postrisebeg = postrisebeg;
    DFMAEvent->prerisebeg = prerisebeg;
    DFMAEvent->postriseend = postriseend;
    DFMAEvent->preriseend = preriseend;
    DFMAEvent->peaksample = peaksample;
    DFMAEvent->basesample = basesample;
    DFMAEvent->prevTS = prevTS;
    DFMAEvent->prerisesum = prerisesum;
    DFMAEvent->postrisesum = postrisesum;

    /* done */

    if (Pars.CurEvNo <= Pars.NumToPrint)
        printf ("exit DFMAEvDecompose_v3:\n");

    return (0);
}
/* ----------------------------------------------------------------- */

/* ----------------------------------------------------------------- */
// (6) bin_dfma
int bin_dfma (GEB_EVENT *GEB_event){
    // ------------------
    // (6.1) Declarations
    // ------------------
    int dtmin_gdssd = -60;        // run 24
    int dtmax_gdssd = -10;        // 

    if (Pars.CurEvNo <= 100){                           //Pars.NumToPrint){
        printf ("entered bin_dfma:\n");
    }

    double dssdfrsi_t, dssdbasi_t;
    double dssdfrsi_t2, dssdbasi_t2;

    // Traces
    float dssd_fr_emax;
    float dssd_ba_emax;
    dssd_fr_emax = 0.0;
    dssd_ba_emax = 0.0;    
    int dssd_fr_subev;
    int dssd_ba_subev;
    dssd_fr_subev = 100000;
    dssd_ba_subev = 100000;

    // PID Gate
    int PID_target = 0; // 0: none, 1: Hg, 2: Ti, 3: contaminant

    #if(1)

    //if(Pars.CurEvNo > 0){
    //if(((DFMAEvent[0].LEDts - t_first)/1E8)>30){
    if (Pars.CurEvNo > 0){
        // printf("\nTest1, event number %i\n",Pars.CurEvNo);
        float cal_e;

        char strg[128];
        int i, j, k;
        int i_ev_mult, i_sub_ev, j_sub_ev_gamma;
        int ndssd;
        int ndfma;
        int nfp;
        int nsubev;
        int trn[100];

        int chp;

        int GebTypeStr (int type, char strg[]);

        if (Pars.CurEvNo <= Pars.NumToPrint){
            printf ("entered bin_dfma:\n");
        }

        //**************************************************************************
        // (6.2) Loop through the coincidence events and fish out GEB_TYPE_DFMA data
        //**************************************************************************

        ndfma = 0;
        ndssd = 0;
        nsubev = 0;
        nfp = 0;

        for (i_ev_mult = 0; i_ev_mult < GEB_event->mult; i_ev_mult++){
            GebTypeStr (GEB_event->ptgd[i_ev_mult]->type, strg);

            if (GEB_event->ptgd[i_ev_mult]->type == 16){
                if (Pars.CurEvNo <= Pars.NumToPrint){
                    printf ("bin_dfma, %2i> %2i, %s, TS=%lli\n", i_ev_mult, GEB_event->ptgd[i_ev_mult]->type, strg, GEB_event->ptgd[i_ev_mult]->timestamp);
                }

                DFMAEvDecompose_v3 ((unsigned int *) GEB_event->ptinp[i_ev_mult], GEB_event->ptgd[i_ev_mult]->length / sizeof (unsigned int), &DFMAEvent[nsubev]);

                if (DFMAEvent[nsubev].tpe == DSSD){
                    ndssd++;
                    ndfma++;
                }
                if (DFMAEvent[nsubev].tpe == FP){
                    nfp++;
                    ndfma++;
                }
                nsubev++;
            }

            //nsubev++;
        }

        // ------------------------------------
        // (6.3) Look at Time Stamp and event #
        // ------------------------------------
        if (DFMAEvent[0].LEDts != 0)
            numDFMA++;
        if (DGSEvent[0].event_timestamp != 0)
            numDGS++;
        if (first && (numDFMA > 100)){
            t_first = DFMAEvent[0].LEDts;
            first = false;
        }
        if (Pars.CurEvNo % 1000000 == 0)
            printf ("Processing event number %i with timestamp %llu. Time elapsed: %i seconds\n", Pars.CurEvNo, DFMAEvent[0].LEDts,
                    int (float (DFMAEvent[0].LEDts - t_first) / 1E8));



    #endif

        ts_prev = DFMAEvent[0].LEDts;

        // ------------
        // (6.4) Traces
        // ------------

        // Get cal_e, dssd_fr_emax, dssd_ba_emax
        for (i_sub_ev = 0; i_sub_ev < nsubev; i_sub_ev++){
            if (DFMAEvent[i_sub_ev].tpe == DSSD){
                if (DFMAEvent[i_sub_ev].tid < BATIDLOW){ 
                    cal_e = double (map_fr[DFMAEvent[i_sub_ev].tid].gain) * (DFMAEvent[i_sub_ev].ehi + double (rand ()) / RAND_MAX -0.5) +double (map_fr[DFMAEvent[i_sub_ev].tid].off);

                    if (cal_e > dssd_fr_emax){
                        dssd_fr_emax = cal_e;
                        dssd_fr_subev = i_sub_ev;
                    }
                }
                if (DFMAEvent[i_sub_ev].tid > FRTIDHIGH){
                    cal_e = double (map_ba[DFMAEvent[i_sub_ev].tid].gain) * (DFMAEvent[i_sub_ev].ehi + double (rand ()) / RAND_MAX - 0.5) +double (map_ba[DFMAEvent[i_sub_ev].tid].off);
                    //cal_e = cal_e+10000;

                    if (cal_e > dssd_ba_emax){
                        dssd_ba_emax = cal_e;
                        dssd_ba_subev = i_sub_ev;
                    }
                }
            }
        }

        // Filling
        if (dssd_fr_emax > 0 && dssd_ba_emax > 0){
            int ring = map_fr[DFMAEvent[dssd_fr_subev].tid].phystrip;
	        int sect = map_ba[DFMAEvent[dssd_ba_subev].tid].phystrip;
	        for( i=0;i<DSSDTRLEN;i++){
		        if(ring < 25)
			        h2_ring_trace[ring-1]->Fill(i,DFMAEvent[dssd_fr_subev].trace[i] & 0x3fff);
		        if(sect < 33)
			        h2_sector_trace[sect-1]->Fill(i,DFMAEvent[dssd_ba_subev].trace[i] & 0x3fff);
	        }
        }

        // ##############################
        // (6.5) S3HITS struct population
        // ##############################
        
        // Reset
        int nRingHits = 0;
        int nSectHits = 0;
        int nS3Hits = 0;
        int nAllS3Hits = 0;
        int jj, ii, i_ri, i_sec; // indicies i_ring, i_sector
        int veto_nS3Hit = 20; // don't want to double count noise. Different from on-line vetoing
        // double E, Bl; // Energy, baseline
        int chnl;
        bool if367gamma = false;
        bool if579gamma = false;
        bool ifPromptGamma = false; // gamma gate v3
        bool ifTimeRandGamma = false;
        long dts = 0;
        int dt_gdssd = 0;
        
        float eg = 0.;

        std::cout << "----- new ev -----" << std::endl;
        // Reset struct members
        for(i=0; i<MAXS3HITS; i++){
            S3Rings[i].channel = -1;
            S3Rings[i].energy = -1.;
            S3Rings[i].ts = 0;
            S3Sects[i].channel = -1;
            S3Sects[i].energy = -1.;
            S3Sects[i].ts = 0;
        }

        // ##### Sector and ring struct filling #####
        for(i_sub_ev=0; i_sub_ev<nsubev; i_sub_ev++){
            double ringE = 0;
            double sectE = 0;
            // 65. DSSD Channels before map file
            h1_dssd_raw_channels->Fill(DFMAEvent[i_sub_ev].tid);

            // Rings
            if((DFMAEvent[i_sub_ev].LEDts > 0) && (DFMAEvent[i_sub_ev].tpe == DSSD) && DFMAEvent[i_sub_ev].tid<40){   // if subevent looks like a reasonable ring one
                double E = 0.;
                double Bl = 0.;
                chnl = 100; // default
                // Check ring ID from DFMAEvent
                chnl = map_fr[DFMAEvent[i_sub_ev].tid].phystrip;

                // 66. DSSD Channels after map file
                h1_dssd_rings_postMap->Fill(chnl);
                if(chnl > 24) continue; // if junk: skip

                // #### Get the energy for this sub ev from its trace ####
                // Baseline = mean of first 15 bins
                for(i=0; i<15; i++) Bl += double(DFMAEvent[i_sub_ev].trace[i] & 0x3fff);
			    Bl /= 15.;
                // Tail integral for bins 815 to end
				for(i=814; i<DSSDTRLEN; i++){
					E += (double)(DFMAEvent[i_sub_ev].trace[i] & 0x3fff); // ring traces are +tive
					E -= Bl;
				}
                if(isnan(E) || E < 2.E4) continue; // skip junk results

                // Store this sub ev's E, chnl, timestamp, and event id
                S3Rings[nRingHits].energy = E; // change to nringhits
                ringE = E;

                // Remap ring channel number to solve discontinuities
                if(REMAPDSSDRINGS == 1){
                    std::cout << "Remapping ring channel number" << std::endl;
                    chnl = DSSDRemap(chnl);
                }

                S3Rings[nRingHits].channel = chnl;
                S3Rings[nRingHits].ts = DFMAEvent[i_sub_ev].LEDts;
                // std::cout << "test ring: nHit:" << nRingHits << ", subev:" << i_sub_ev << ", E:" << S3Rings[nRingHits].energy << ", chnl:" << S3Rings[nRingHits].channel << ", ts:" << S3Rings[nRingHits].ts << std::endl;
                nRingHits++;

                // Hist 3 filling
                h2_ring_vs_trace_tail_integ->Fill(chnl,E);

                // Keep whole trace for later
                for(int trlen=0; trlen<DSSDTRLEN; trlen++){
                    S3Rings[nRingHits].trace[trlen] = (double)(DFMAEvent[i_sub_ev].trace[trlen] & 0x3fff);
                }
            }
            // Sectors
            if((DFMAEvent[i_sub_ev].LEDts > 0) && (DFMAEvent[i_sub_ev].tpe == DSSD) && DFMAEvent[i_sub_ev].tid>160){   // if subevent looks like a reasonable sect one
                double E = 0.;
                double Bl = 0.;
                chnl = 100; // default
                // Check sector ID from DFMAEvent
                chnl = map_ba[DFMAEvent[i_sub_ev].tid].phystrip;
                
                // 67. DSSD Channels after map file
                h1_dssd_sects_postMap->Fill(chnl);
                if(chnl > 32) continue; // if junk: skip

                // #### Get the energy for this sub ev from its trace ####
                // Baseline = mean of first 15 bins
                for(i=0; i<15; i++) Bl += double(DFMAEvent[i_sub_ev].trace[i] & 0x3fff);
			    Bl /= 15.;
                // Tail integral for bins 815 to end
				for(i=814; i<DSSDTRLEN; i++){
					E -= (double)(DFMAEvent[i_sub_ev].trace[i] & 0x3fff); // sector traces are -tive
					E += Bl;
				}
                if(isnan(E) || E < 2.E4) continue; // skip junk results

                // Store this sub ev's E, chnl, timestamp, and subevent id
                S3Sects[nSectHits].energy = E; // change to nsecthits
                sectE = E;
                S3Sects[nSectHits].channel = chnl;
                S3Sects[nSectHits].ts = DFMAEvent[i_sub_ev].LEDts;
                // std::cout << "test sect: nHit:" << nSectHits << ", subev:" << i_sub_ev << ", E:" << S3Sects[nSectHits].energy << ", chnl:" << S3Sects[nSectHits].channel << ", ts:" << S3Sects[nSectHits].ts << std::endl;
                nSectHits++;

                // Hist 2 filling
                h2_sect_vs_trace_tail_integ->Fill(chnl,E);

                // Keep whole trace for later
                for(int trlen=0; trlen<DSSDTRLEN; trlen++){
                    S3Sects[nSectHits].trace[trlen] = (double)(DFMAEvent[i_sub_ev].trace[trlen] & 0x3fff);
                }
            }
        } // sub ev for loop

        // Hist 21, 22 filling
        h1_ringMult->Fill(nRingHits);
        h1_sectMult->Fill(nSectHits);
        h2_ringMult_sectMult->Fill(nSectHits,nRingHits);

        // Hist 61 ring vs all other rings in this event
        // for(i=0; i<nRingHits; i++){
        //     for(int j=0; j<nRingHits; j++){
        //         if(i==j) continue;
        //         // h2_ring_vs_ring_rawDSSD->Fill(i,j);
        //     }
        // }


        // ### Kinematics ###
        // Declarations
        GKinematics R = Initialise();
        TVector3 offset_vec;
        TVector3 gamma_vec;
        double gamma_theta;
        double gamma_phi;

        // ##### GRSI TS3.cxx style sort with charge sharing 'addback' for neighbouring ring hits #####
        for(j=0; j<nSectHits; j++){
            for(i=0; i<nRingHits; i++){ // for each sect, check all rings
                // Check for defaults. Hasn't found energy, chnl, ts data = skip
                if(S3Rings[i].energy == -1. || S3Rings[i].channel == -1 || S3Rings[i].ts == 0) continue;
                if(S3Sects[j].energy == -1. || S3Sects[j].channel == -1 || S3Sects[j].ts == 0) continue;

                // Hist 6 filling
                h2_ring_trE_vs_sect_trE->Fill(S3Sects[i].energy,S3Rings[i].energy);
                // Hist 7 filling
                h2_phi_r_hitpat->Fill(Sect_to_Phi(S3Sects[i].channel), Ring_to_R(S3Rings[i].channel)); // Polar
            
                // Check front back time
                long int dts = S3Rings[i].ts - S3Sects[j].ts; // sect signals should be first, final - initial
                h1_d_TS_frontBack->Fill(dts);
                
                if(dts > 0. && dts < 11.){
                    // Check Sect E vs Ring E
                    long int dE = S3Sects[j].energy - S3Rings[i].energy;
                    h2_ringE_sectE->Fill(S3Sects[j].energy,S3Rings[i].energy);
                    h2_ringE_sectE_addback_w_good->Fill(S3Sects[j].energy,S3Rings[i].energy);

                    if(abs(dE) < 130000.){ // how far from y=x is allowed
                        // Good events. Passed one timestamp and energy gate.
                        // Bypass everything. These are good events
                        h2_ringE_sectE_addback_w_good_Egate->Fill(S3Sects[j].energy,S3Rings[i].energy);

                        S3Hits[nS3Hits].if_plot = true;
                        S3Hits[nS3Hits].if_addback_needed = false;
                        // Energy
                        S3Hits[nS3Hits].ring_trE = S3Rings[i].energy;
                        S3Hits[nS3Hits].sect_trE = S3Sects[j].energy;
                        // Channel #
                        S3Hits[nS3Hits].ring = S3Rings[i].channel;
                        S3Hits[nS3Hits].sector = S3Sects[j].channel;
                        // Timestamp
                        S3Hits[nS3Hits].ringts = S3Rings[i].ts;
                        S3Hits[nS3Hits].sectts = S3Sects[j].ts;
                        // Waveform/trace
                        for(int trlen=0; trlen<DSSDTRLEN; trlen++){
                            S3Hits[nS3Hits].ring_trace[trlen] = S3Rings[i].trace[trlen];
                            S3Hits[nS3Hits].sect_trace[trlen] = S3Sects[j].trace[trlen];
                        
                        }
                        // Counter
                        nS3Hits++;
                    } // if sectE, ringE ~ y=x line

                    // Worse data
                    // No ring E ~ sect E but could be redeemed with addback
                    else{
                        // Flag these ring/sect hits for reevaluation
                        S3Rings[i].if_problem = true;
                        S3Sects[j].if_problem = true;
                    } // else (bad data)
                } // if succeed fr ba time gate

            } // for j sects
        } // for i rings

        // Reevalutaion of hits which didn't pass y~x E gate
        // j: sectors, i:rings, k: rings again

        for(j=0; j<nSectHits; j++){
            if(S3Sects[j].if_problem){
                for(i=0; i<nRingHits; i++){ // for each sect, check all rings
                    if(S3Rings[i].if_problem){
                        for(k=0; k<nRingHits; k++){ // for each sect, check all rings
                            if(S3Rings[k].if_problem){
                                // No double counting, or looking at the same hit twice
                                if(k > i){
                                    long int dts_1 = S3Rings[i].ts - S3Sects[j].ts; // sect signals should be first, final - initial
                                    long int dts_2 = S3Rings[k].ts - S3Sects[j].ts;
                                    
                                    if(dts_1 > 0 && dts_1 < 11 && dts_2 > 0 && dts_2 < 11){
                                        int ringDifference = S3Rings[i].channel - S3Rings[k].channel;
                                        int ringIDReconstruct = 0;
                                        double ringEReconstruct = 0.;
                                        
                                        if(ringDifference == -1 || ringDifference == 1){ // adjacent rings
                                            // Reconstruct ring energy
                                            ringEReconstruct = S3Rings[i].energy + S3Rings[k].energy;
                                            h2_ringE_sectE_addback->Fill(S3Sects[j].energy,ringEReconstruct);
                                            h2_ringE_sectE_addback_w_good->Fill(S3Sects[j].energy,ringEReconstruct);


                                            if(abs(ringEReconstruct - S3Sects[j].energy) < 130000.){ // try y~x E gate again
                                                // These hits are worth building into an S3Hit with their addback energy
                                                h2_ringE_sectE_postSort_gated->Fill(S3Sects[j].energy,ringEReconstruct);
                                                h2_ringE_sectE_addback_w_good_Egate->Fill(S3Sects[j].energy,ringEReconstruct);

                                                // Which ring is the inner one?
                                                if(ringDifference == -1) ringIDReconstruct = S3Rings[i].channel;
                                                if(ringDifference == 1) ringIDReconstruct = S3Rings[k].channel;

                                                // Populate S3Hits
                                                S3Hits[nS3Hits].if_plot = true;
                                                S3Hits[nS3Hits].if_addback_needed = true;
                                                S3Hits[nS3Hits].ring_trE = ringEReconstruct;
                                                S3Hits[nS3Hits].sect_trE = S3Sects[j].energy;
                                                S3Hits[nS3Hits].ring = ringIDReconstruct;
                                                S3Hits[nS3Hits].sector = S3Sects[j].channel;
                                                S3Hits[nS3Hits].ringts = S3Rings[i].ts;
                                                S3Hits[nS3Hits].sectts = S3Sects[j].ts;
                                                for(int trlen=0; trlen<DSSDTRLEN; trlen++){
                                                    S3Hits[nS3Hits].ring_trace[trlen] = S3Rings[i].trace[trlen];
                                                    S3Hits[nS3Hits].sect_trace[trlen] = S3Sects[j].trace[trlen];
                                                }
                                                nS3Hits++;

                                            } // if E gate

                                        } // if adjacent rings
                                    
                                    } // if both i and k are time coincident with j

                                } // if k not <= i
                            } // if rings k problem
                        } // for k ring hits
                    } // if rings i problem
                } // for i ring hits
            } // if sect j problem
        } // for j sect hits




        // ########################
        // (6.6) Histogram filling
        // ########################
        for(i=0; i<nS3Hits; i++){ // Go over all S3 hits (verified ring, sect hit pairs) considered in this event (in this run of bin_dfma)

            // ##### PID #####

            h2_sectE_vs_sectID->Fill(S3Hits[i].sector,S3Hits[i].sect_trE);
            h2_ringE_vs_sectID->Fill(S3Hits[i].sector,S3Hits[i].ring_trE);

            int PIDoutcome = 0; // 0=none, 1=Hg, 2=Ti/Sn, 3=contaminant
            int currentSect = S3Hits[i].sector; // go to 0 based indexing
            // std::cout << "Sect " << currentSect << std::endl;
            
            // Sect E, Ring E GCut gate
            if(target_EvsE_cut->IsInside(S3Hits[i].ring_trE,S3Hits[i].sect_trE) == false){
                std::cout << "Event vetod" << std::endl;
                // continue;
            }

            
            // Sectorwise PID cut usage
            // Hg PID cut usage
            if(BEAMTARGETCONFIG == 1){ // Hg + Sn has Hg visible in outer rings
                if(SectPIDHgCuts[currentSect] == nullptr) continue;
                if(SectPIDHgCuts[currentSect]->IsInside(S3Hits[i].ring,S3Hits[i].sect_trE)) PIDoutcome = 1;
            }
            
            if(BEAMTARGETCONFIG == 0){
                // Ti Target
                if(SectPIDTiCuts[currentSect] == nullptr) continue; // no cuts available for broken sectors
                if(SectPIDTiCuts[currentSect]->IsInside(S3Hits[i].ring,S3Hits[i].sect_trE)) PIDoutcome = 2;
            }
            
            if(BEAMTARGETCONFIG == 1){
                // Sn Target
                if(SectPIDSnCuts[currentSect] == nullptr) continue; // no cuts available for broken sectors
                if(SectPIDSnCuts[currentSect]->IsInside(S3Hits[i].ring,S3Hits[i].sect_trE)) PIDoutcome = 2;
            }

            // 64.1
            if(PIDoutcome == 2) h2_sectE_vs_ring_PID_postSort_targ->Fill(S3Hits[i].ring,S3Hits[i].sect_trE);
            // 64.2
            if(PIDoutcome == 1) h2_sectE_vs_ring_PID_postSort_beam->Fill(S3Hits[i].ring,S3Hits[i].sect_trE);

            // Hist 49, 49.2 filling
            h2_ringE_vs_ringID_noPID_postSort->Fill(S3Hits[i].ring,S3Hits[i].ring_trE);
            h2_sectE_vs_ringID_noPID_postSort->Fill(S3Hits[i].ring,S3Hits[i].sect_trE);

            // Hist 58, 58.2 filling
            h2_ringE_vs_ringID_postSort_sectorWise[currentSect]->Fill(S3Hits[i].ring,S3Hits[i].ring_trE);
            h2_sectE_vs_ringID_postSort_sectorWise[currentSect]->Fill(S3Hits[i].ring,S3Hits[i].sect_trE);

            // ### Reanalyse traces ###

            // Use traces for gating
            /*
            if(S3Hits[i].ring == 24) continue; //ring 24
            if(S3Hits[i].ring < 7) continue;
            bool pass_trace_gate = true;
            for(int trlen = 550; trlen < 900; trlen++){
                // std::cout << S3Hits[i].ring-7 << trlen << S3Hits[i].ring_trace[trlen] << std::endl;
                if(RingCutVect[S3Hits[i].ring-7]->IsInside(trlen,S3Hits[i].ring_trace[trlen]) == false) pass_trace_gate = false;
            }
            if(pass_trace_gate == false) continue;
            */

            // Hg
            if(S3Hits[i].if_plot == true){
                if(S3Hits[i].sect_trE != 0.){
                    if(PIDoutcome == 1){
                        for(int trlen=0;trlen<DSSDTRLEN;trlen++){
                            h2_Hg_ring_trace[S3Hits[i].ring-1]->Fill(trlen,S3Hits[i].ring_trace[trlen]);
                            h2_Hg_sector_trace[S3Hits[i].sector-1]->Fill(trlen,S3Hits[i].sect_trace[trlen]);
                        }
                    }
                    // Ti/Sn
                    if(PIDoutcome == 2){
                        for(int trlen=0;trlen<DSSDTRLEN;trlen++){                          
                            h2_Ti_ring_trace[S3Hits[i].ring-1]->Fill(trlen,S3Hits[i].ring_trace[trlen]);
                            h2_Ti_sector_trace[S3Hits[i].sector-1]->Fill(trlen,S3Hits[i].sect_trace[trlen]);
                        }
                    }
                }
            }




            // ##### KINEMATICS #####

            // Only permit good events
            if(PIDoutcome != 2) continue; // 1: Beam kinematic solution, 2: target kinematic solution

            // Known offset vector
            offset_vec.SetXYZ(0.32,-3.26,0); // Centre of S3 to beam, mm

            // Calculate ion vectors
            // target detected, Hg inferred
            if(PIDoutcome == 2){
			    TVector3 target_vec = Generate_S3_vector(S3Hits[i].ring,S3Hits[i].sector); // ring,sector -> TVector3
                if(IFXYOFFSETCORRECT) target_vec = target_vec + offset_vec;
                R = Calculate_angle_dependent_params(target_vec,R,true); // all of catkin that depends on lab angle
                // target and beam parameters are now done. Ready for Doppler correction
            }

            

            // Kinematics debugging
            h3_XYZ_target->Fill(R.vec1.X(),R.vec1.Y(),R.vec1.Z());
            h3_XYZ_beam->Fill(R.vec2.X(),R.vec2.Y(),R.vec2.Z());

            
            // ##### Check with gamma rays from DGSEventDecompose_v3 #####
            for(int ij=0; ij < ng; ij++){ // loop over all gammas attributed to this event. ij because running out of letters
                // Reject E(gamma) under 20 keV
                if(DGSEvent[ij].ehi < 20.) continue;
  
                if(DGSEvent[ij].tpe != GE && DGSEvent[ij].flag != 0) continue;

                // TimeStamp gamma, dssd comparison
                dt_gdssd = DGSEvent[ij].event_timestamp - S3Hits[i].sectts;
                // Hist 39 filling
                h1_d_TS_gammaDSSD_postSort->Fill(dt_gdssd);

                // Prompt gamma?
                if(dt_gdssd > 20. && dt_gdssd < 60.){ // 200 to 450 us gamma-silicon timing window
                    ifPromptGamma = true;   
                } 
                if(dt_gdssd > -40. && dt_gdssd < 0.){
                    ifTimeRandGamma = true;
                }

                // if delta(timestamp_gamma,timestamp_DSSD) is too big or small = fail, skip this hit
                // if(ifPromptGamma == false && ifTimeRandGamma == false) continue;
                // if(ifTimeRandGamma == true) continue;
                

                // Background H1
                if(ifTimeRandGamma) h1_gamma_time_rand_bg->Fill(DGSEvent[ij].ehi);


                // Use gammasphere id to get where the gamma hit
                int gsid = DGSEvent[ij].id;
                // std::cout << "GSID: " << gsid << std::endl;

                // Reject junk GS module ID #
                if(gsid > 109) continue;

                gamma_theta = angtheta[gsid-1]*M_PI/180;
                gamma_phi = angphi[gsid-1]*M_PI/180;
                // Put this information into a TVector3
                gamma_vec.SetMagThetaPhi(1,gamma_theta,gamma_phi);


                // Hist 18,19 filling
                // h1_gammaTheta->Fill(gamma_theta,gammaThetaWeight(gamma_theta)); // args: data for hist, weighting based on nModules in GS ring
                // h1_gammaPhi->Fill(gamma_phi,gammaPhiWeight(gamma_phi));

                // ##########################################
                // ### Beam and target Doppler correction ###
                // ##########################################
                eg = DGSEvent[ij].ehi;

                R = Doppler_correct_Egamma(eg, gamma_vec, R); // overwrite R so gamma info is included

                // Hist 16.1, 17.1 filling
                if(ifPromptGamma){
                    h1_ehiG_beamDopp->Fill(R.E_0_rec);
                    h1_ehiG_targDopp->Fill(R.E_0_ej);
                    h1_ehiG_noDopp->Fill(eg);
                }
                if(ifTimeRandGamma) h1_gamma_time_rand_bg_beamDopp->Fill(R.E_0_rec);
                h2_ehiG_beamDopp_GSID->Fill(R.E_0_rec,gsid);
                h2_ehiG_targDopp_GSID->Fill(R.E_0_ej,gsid);

                // Hist 59.
                // if(PIDoutcome == 1){ // only Hg hits in Si allowed. Hg correction applied
                    h1_Egamma_beta_beam_per_ring[S3Hits[i].ring]->Fill(R.E_0_rec);
                // }


                // 2026 Gamma spec
                // Hists 71.a,b,c,d gamma spec, prompt, beam doppler across Gosia bins
                if(ifPromptGamma){
                    if(S3Hits[i].ring > 8 && S3Hits[i].ring < 13) h1_gamma_prompt_beamDopp_r9_r12->Fill(R.E_0_rec); // rings 9-12
                    if(S3Hits[i].ring > 12 && S3Hits[i].ring < 17) h1_gamma_prompt_beamDopp_r13_r16->Fill(R.E_0_rec); // rings 13-16
                    if(S3Hits[i].ring > 16 && S3Hits[i].ring < 21) h1_gamma_prompt_beamDopp_r17_r20->Fill(R.E_0_rec); // rings 17-20
                    if(S3Hits[i].ring > 20 && S3Hits[i].ring < 25) h1_gamma_prompt_beamDopp_r21_r24->Fill(R.E_0_rec); // rings 21-24
                }
                // 72.a,b,c,d gamma spec, prompt, targ doppler across Gosia bins
                if(ifPromptGamma){
                    if(S3Hits[i].ring > 8 && S3Hits[i].ring < 13) h1_gamma_prompt_targDopp_r9_r12->Fill(R.E_0_ej); // rings 9-12
                    if(S3Hits[i].ring > 12 && S3Hits[i].ring < 17) h1_gamma_prompt_targDopp_r13_r16->Fill(R.E_0_ej); // rings 13-16
                    if(S3Hits[i].ring > 16 && S3Hits[i].ring < 21) h1_gamma_prompt_targDopp_r17_r20->Fill(R.E_0_ej); // rings 17-20
                    if(S3Hits[i].ring > 20 && S3Hits[i].ring < 25) h1_gamma_prompt_targDopp_r21_r24->Fill(R.E_0_ej); // rings 21-24
                }
                // 73.a,b,c,d gamma spec, time random, beam doppler across Gosia bins
                if(ifTimeRandGamma){
                    if(S3Hits[i].ring > 8 && S3Hits[i].ring < 13) h1_gamma_bg_beamDopp_r9_r12->Fill(R.E_0_rec); // rings 9-12
                    if(S3Hits[i].ring > 12 && S3Hits[i].ring < 17) h1_gamma_bg_beamDopp_r13_r16->Fill(R.E_0_rec); // rings 13-16
                    if(S3Hits[i].ring > 16 && S3Hits[i].ring < 21) h1_gamma_bg_beamDopp_r17_r20->Fill(R.E_0_rec); // rings 17-20
                    if(S3Hits[i].ring > 20 && S3Hits[i].ring < 25) h1_gamma_bg_beamDopp_r21_r24->Fill(R.E_0_rec); // rings 21-24
                }
                // 74.a,b,c,d gamma spec, time random, targ doppler across Gosia bins
                if(ifTimeRandGamma){
                    if(S3Hits[i].ring > 8 && S3Hits[i].ring < 13) h1_gamma_bg_targDopp_r9_r12->Fill(R.E_0_ej); // rings 9-12
                    if(S3Hits[i].ring > 12 && S3Hits[i].ring < 17) h1_gamma_bg_targDopp_r13_r16->Fill(R.E_0_ej); // rings 13-16
                    if(S3Hits[i].ring > 16 && S3Hits[i].ring < 21) h1_gamma_bg_targDopp_r17_r20->Fill(R.E_0_ej); // rings 17-20
                    if(S3Hits[i].ring > 20 && S3Hits[i].ring < 25) h1_gamma_bg_targDopp_r21_r24->Fill(R.E_0_ej); // rings 21-24
                }

                // Hist 55.
                if(ifPromptGamma){
                    h2_Egamma_ring_beamDopp_postSort->Fill(S3Hits[i].ring,R.E_0_rec);
                    h2_Egamma_ring_targDopp_postSort->Fill(S3Hits[i].ring,R.E_0_ej);
                    h2_Egamma_ring_noDopp_postSort->Fill(S3Hits[i].ring,eg);
                }
                
            } // ng
            

            // ##################################
            // ### PHI OFFSET ITERATION CHECK ###
            // ##################################
            for(int i_phi=0; i_phi<32; i_phi++){
                // Calculate ion vectors
                // target detected, Hg inferred
                if(PIDoutcome == 2){
                    TVector3 target_vec = Generate_S3_vector(S3Hits[i].ring,S3Hits[i].sector+i_phi); // ring,sector -> TVector3
                    if(IFXYOFFSETCORRECT) target_vec = target_vec + offset_vec;
                    R = Calculate_angle_dependent_params(target_vec,R,true); // all of catkin that depends on lab angle
                    // target and beam parameters are now done. Ready for Doppler correction
                }

                
                // ##### Check with gamma rays from DGSEventDecompose_v3 #####
                for(int ij=0; ij < ng; ij++){ // loop over all gammas attributed to this event. ij because running out of letters
                    // Reject E(gamma) under 20 keV
                    if(DGSEvent[ij].ehi < 20.) continue;
    
                    if(DGSEvent[ij].tpe != GE && DGSEvent[ij].flag != 0) continue;

                    // TimeStamp gamma, dssd comparison
                    dt_gdssd = DGSEvent[ij].event_timestamp - S3Hits[i].sectts;
                    // Hist 39 filling
                    // h1_d_TS_gammaDSSD_postSort->Fill(dt_gdssd);

                    // Prompt gamma?
                    if(dt_gdssd > 20. && dt_gdssd < 60.){ // 200 to 450 us gamma-silicon timing window
                        ifPromptGamma = true;   
                    } 
                    if(dt_gdssd > -40. && dt_gdssd < 0.){
                        ifTimeRandGamma = true;
                    }

                    // if delta(timestamp_gamma,timestamp_DSSD) is too big or small = fail, skip this hit
                    // if(ifPromptGamma == false && ifTimeRandGamma == false) continue;
                    // if(ifTimeRandGamma == true) continue;
                    

                    // Background H1
                    // if(ifTimeRandGamma) h1_gamma_time_rand_bg->Fill(DGSEvent[ij].ehi);


                    // Use gammasphere id to get where the gamma hit
                    int gsid = DGSEvent[ij].id;
                    // std::cout << "GSID: " << gsid << std::endl;

                    // Reject junk GS module ID #
                    if(gsid > 109) continue;

                    gamma_theta = angtheta[gsid-1]*M_PI/180;
                    gamma_phi = angphi[gsid-1]*M_PI/180;
                    // Put this information into a TVector3
                    gamma_vec.SetMagThetaPhi(1,gamma_theta,gamma_phi);


                    // Hist 18,19 filling
                    // h1_gammaTheta->Fill(gamma_theta,gammaThetaWeight(gamma_theta)); // args: data for hist, weighting based on nModules in GS ring
                    // h1_gammaPhi->Fill(gamma_phi,gammaPhiWeight(gamma_phi));

                    // ##########################################
                    // ### Beam and target Doppler correction ###
                    // ##########################################
                    eg = DGSEvent[ij].ehi;

                    if(ifPromptGamma){
                        R = Doppler_correct_Egamma(eg, gamma_vec, R); // overwrite R so gamma info is included

                        h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort[i_phi]->Fill(R.E_0_rec,R.gccos2);
                        h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort[i_phi]->Fill(eg,R.gccos2);
                        h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort[i_phi]->Fill(R.E_0_ej,R.gccos);
                        h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort[i_phi]->Fill(eg,R.gccos);

                        if(S3Hits[i].sector == 3){
                            h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort_Sect3[i_phi]->Fill(R.E_0_rec,R.gccos2);
                            h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort_Sect3[i_phi]->Fill(eg,R.gccos2);
                            h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort_Sect3[i_phi]->Fill(R.E_0_ej,R.gccos);
                            h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort_Sect3[i_phi]->Fill(eg,R.gccos);
                        }
                    } // if prompt
                } // ng
                
            } // i_phi


            // Apply gates that use gamma data
            // if(if367gamma == false && if579gamma == false) continue; // no good gammas = fail
            // if(ifRejectGamma == true) continue; // found a bad gamma = fail, skip this S3Hit. Good gamma or no gamma = pass

            if(S3Hits[i].if_plot == true){
                // Hist 2 filling moved
                // Hist 3 filling moved
                // Hist 4 filling
                // h2_sect_vs_time_over_thresh->Fill(S3Hits[i].sect_TOT, S3Hits[i].sector);
                // Hist 5 filling
                // h2_ring_vs_time_over_thresh->Fill(S3Hits[i].ring_TOT, S3Hits[i].ring);
                // Hist 6 filling (reuses members of S3Hits)
                // h2_ring_trE_vs_sect_trE->Fill(S3Hits[i].sect_trE, S3Hits[i].ring_trE);
                // Hist 7 filling
                // h2_phi_r_hitpat->Fill(RingSect_to_X(S3Hits[i].ring,S3Hits[i].sector), RingSect_to_Y(S3Hits[i].ring,S3Hits[i].sector)); // Cart
                // h2_phi_r_hitpat->Fill(Sect_to_Phi(S3Hits[i].sector), Ring_to_R(S3Hits[i].ring)); // Polar
                // Hist 8 filling
                // h1_d_TS_frontBack_mult2->Fill(double(S3Hits[i].ringts - S3Hits[i].sectts));
                // Hist 9 filling
                // h2_d_ts_d_E->Fill(double(S3Hits[i].ringts - S3Hits[i].sectts), (S3Hits[i].sect_trE-S3Hits[i].ring_trE));
                // Hist 10 filling
                // h2_d_ts_mean_E->Fill(double(S3Hits[i].ringts - S3Hits[i].sectts), (S3Hits[i].sect_trE+S3Hits[i].ring_trE)/2.);
                // Hist 11 filling
                // h2_d_ts_vs_ring->Fill(double(S3Hits[i].ringts - S3Hits[i].sectts), S3Hits[i].ring);
                // Hist 12 filling
                // h2_d_ts_vs_sect->Fill(double(S3Hits[i].ringts - S3Hits[i].sectts), S3Hits[i].sector);
                // Hist 13 filling
                h1_ringE->Fill(S3Hits[i].ring_trE);
                // Hist 14 filling
                h1_sectE->Fill(S3Hits[i].sect_trE);
                // Hist 15 filling
                h1_ngammas->Fill(ng);
                // Hist 24, 25 filling
                h2_sectE_vs_ID_postSort->Fill(S3Hits[i].sector,S3Hits[i].sect_trE);
                h2_ringE_vs_ID_postSort->Fill(S3Hits[i].ring,S3Hits[i].ring_trE);
                h2_sectE_vs_ringID_postSort->Fill(S3Hits[i].ring,S3Hits[i].sect_trE);
                // Hist 26.2 filling
                h2_ringE_sectE_postSort_PID->Fill(S3Hits[i].sect_trE,S3Hits[i].ring_trE);
                // Hist 27 filling
                h2_hitpat_postSort->Fill(Sect_to_Phi(S3Hits[i].sector), Ring_to_R(S3Hits[i].ring)); // Polar
                // Hist 35, 36, 37 filling
                h1_ringMult_postSort->Fill(nRingHits);
                h1_sectMult_postSort->Fill(nSectHits);
                h2_ringMult_sectMult_postSort->Fill(nSectHits,nRingHits);
                // Hist 1 filling
                // h2_dTgdssd_ehi->Fill(dt_gdssd, eg_dopp);
                // Hist 42, 43 filling
                h2_ringMult_ringE_postSort->Fill(S3Hits[i].ring_trE,nRingHits);
                h2_sectMult_sectE_postSort->Fill(S3Hits[i].sect_trE,nSectHits);
                // Hist 45 filling
                h2_hitMult_sectE_postSort->Fill(S3Hits[i].sect_trE,nS3Hits);
            }
        } // iterate over S3Hits

        // Section to iterate over all sub events within this event
        for(i=0;i<nS3Hits;i++){
            for(j=0;j<nS3Hits;j++){
                if(i==j) continue;
                // Hist 56, 57 filling
                h2_ring_vs_ring_postSort->Fill(S3Hits[i].ring,S3Hits[j].ring);
                h2_sect_vs_sect_postSort->Fill(S3Hits[i].sector,S3Hits[j].sector);
            }
        }

        

        // Hist 1. X: dT between gamma and ion, Y: gamma E
        // for (i_sub_ev = 0; i_sub_ev < nsubev; i_sub_ev++){
        //     if ((DFMAEvent[i_sub_ev].LEDts > 0) && (DFMAEvent[i_sub_ev].tpe == DSSD) && (DFMAEvent[i_sub_ev].ehi>10000) && (DFMAEvent[i_sub_ev].tid>160) && (ng > 0)){
        //         for (j_sub_ev_gamma = 0; j_sub_ev_gamma < ng; j_sub_ev_gamma++){
        //             dTgdssd = double (DGSEvent[j_sub_ev_gamma].event_timestamp) - double (DFMAEvent[j_sub_ev_gamma].LEDts);
        //             h2_dTgdssd_ehi->Fill (dTgdssd, DGSEvent[j_sub_ev_gamma].ehi);
        //         }
        //     }
        // }




        //<><><><><><><><><><><><>
        // (6.7) Print statements
        //<><><><><><><><><><><><>

        if (Pars.CurEvNo <= Pars.NumToPrint){

            printf ("Print statements at end of bin_dfma\n");

            for (i = 0; i < 1; i++){

                printf ("\n\n\nwe have %i gamma rays\n", ng);
                printf ("%2i> ", i);
                printf ("chan_id=%i; ", DGSEvent[i].chan_id);
                printf ("board_id=%i; ", DGSEvent[i].board_id);
                printf ("id =%i; ", DGSEvent[i].id);
                printf ("tpe=%i; ", DGSEvent[i].tpe);
                printf ("tid=%i; ", DGSEvent[i].tid);
                printf ("EventTS=%llu; ", DGSEvent[i].event_timestamp);
                printf ("ehi=%i ", DGSEvent[i].ehi);
                printf ("\n\n\n");
            }
        }

        // debug list the dssd events we found 

        if (Pars.CurEvNo <= Pars.NumToPrint){
            printf ("Event %d\n", Pars.CurEvNo);
            printf ("We have %i DFMA subevent(s)\n", nsubev);
            for (i = 0; i < nsubev; i++){
                printf ("%2i> ", i);
                printf ("chan_id=%i; ", DFMAEvent[i].chan_id);
                printf ("board_id=%i; ", DFMAEvent[i].board_id);
                printf ("id =%i; ", DFMAEvent[i].id);
                printf ("tpe=%i; ", DFMAEvent[i].tpe);
                printf ("tid=%i; ", DFMAEvent[i].tid);
                printf ("LEDTS=%llu; ", DFMAEvent[i].LEDts);
                printf ("ehi=%8i ", DFMAEvent[i].ehi);
                printf ("\n\n\n\n");
                fflush (stdout);
            };
        }

        // done

        if (Pars.CurEvNo <= Pars.NumToPrint)
            printf ("exit bin_dfma\n");

        return (0);
    }
}
/* ----------------------------------------------------------------- */
