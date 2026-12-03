// Header to go with bin_dfma_200Hg.cc
// Contains some of the declarations originally kept there.

// ---------------------
// INITIAL DECLARATIONS
// ---------------------

// Kinematics and coulex
#define BEAMMASS 186270.82 // MeV/c2 200Hg
#define TARGETMASS 111780. // MeV/c2 120Sn
// #define TARGETMASS 44663.584 // MeV/c2 48Ti
#define EBEAM 740. // Energy post target (Sn from SRIM)
#define ZDIST 63.7 // mm between target and S3 z axis

// Which beam target config? 0, 1, 2, 3 - 200Hg+Ti, 200Hg+Sn, 202Hg+Ti, 202Hg+Sn
#define BEAMTARGETCONFIG 1
#define REMAPDSSDRINGS 0
#define IFXYOFFSETCORRECT 1
#define DSSDTRLEN 974
#define MCPTRLEN 10

//#define SICH
#define RCH  4
#define LCH  3
#define UPCH  5
#define DOWNCH  7
#define PPACDE 9
#define TOFCH 11
#define WHEELCH 11
#define WHEEL2CH 11
#define SICH 10

#define EnergyFromTrace 0
#define SmoothOrNot 1
#define WITHDGS 1

// Change DSSD tid info here-> 

#define FRTIDLOW 1              //1
#define FRTIDHIGH 160           //160
#define BATIDLOW 161            //161
#define BATIDHIGH 320           //320
#define NUMFR 160               //160
#define NUMBA 160               //160
#define NUMSTRIPS 320           //320
#define NUMSTRIPSBOX 320        //320

/* Doppler correction and Ge calibrations */

#define NGSGE 110
#define MAXNUMGE 15
#define MAXNUMDEC 4
#define MAXNUMSI 10
#define MAXS3HITS 20

// Micron S3 DSSD
#define NRINGS 25
#define NSECTORS 32


// Reaction/kinematics struct. Greg's copy of Catkin
struct GKinematics{
    double lab_angle_ej;
    double lab_angle_rec;
    double cm_angle_ej;
    double cm_angle_rec;

    double lab_E_ej;
    double lab_E_rec;

    double cm_lab_ratio;

    double mass_ej;
    double mass_rec;

    bool inverse;

    double beamE;

    // Copy of Catkin numbers (angle independent)
    double y;
    double betac;
    double ecmi;
    double ecmf;
    double e3cm;
    double beta3c;
    double y_new;
    double c;

    // Copy of Catkin numbers (angle dependent)
    double cosagl; // Cos(lab_ej [rads])
    double b;
    double a;
    double d2;
    double b3L1;
    double y_loop;
    double y_adj;
    double angl4;
    double b3L2;
    double y_loop2;
    double y_adj2;
    double angl4_2;
    double Q_value = 0;

    // Second solution
    bool if_second_solution = false;
    double lab_angle_ej2;
    double cm_angle_ej2;
    double lab_E_ej2;
    double cm_lab_ratio2;
    double lab_angle_rec2;
    double lab_E_rec2;

    // Vectors
    TVector3 vec1; // from S3
    TVector3 vec2; // inferred from vec1

    // Save stuff from doppler correction
    double gccos2; // recoil
    double gccos; // ejectile
    
    double lor_ej;
    double lor_rec;
    
    double beta_ej;
    double beta_rec;

    double E_0_ej; // Gamma E_zero i.e. restored to intrinsic frame
    double E_0_rec;
};

// Final struct that S3 DSSD info goes to
struct s3_hit
{
	int 	ring;      // ring ID (25 max)
	int 	sector;    // sector ID (32 max)
	double	ringE;     // energies
	double	sectE;
	long	ringts;    // timestamps
	long	sectts;
	double	ring_trE;  // trace energies (tail integral)
	double	sect_trE;
    double  ring_TOT;  //                (time-over-threshold)
    double  sect_TOT;
    bool    if_plot = false;   // if event passes gates -> do Fill()
    double 	ring_trace[DSSDTRLEN];
    double 	sect_trace[DSSDTRLEN];
	bool	if_addback_needed = false;
};
struct s3_hit S3Hits[MAXS3HITS];
struct s3_hit AllS3Hits[MAXS3HITS];

// Fundamental struct for building matching hits
struct s3_data{
    int                channel;    // ring or sector ID of sub ev
    double              energy;    // ring or sector E of sub ev
    unsigned long int       ts;    // sub ev timestamp from DFMAEvent
    double 	  trace[DSSDTRLEN];	   // trace from DFMAEvent
	bool	if_problem = false;
};
struct s3_data S3Rings[MAXS3HITS];
struct s3_data S3Sects[MAXS3HITS];

struct strip_type
{
    int phystrip;
    int thr;
    float off;
    float gain;
    int baseline;
};

struct strip_type map_fr[NUMSTRIPS + 1];
struct strip_type map_ba[NUMSTRIPS + 1];
struct strip_type map_box[NUMSTRIPSBOX + 1];

struct clover_map
{
    float gain;
    float off;
};

struct clover_map clmap[21];

struct recoil_pu_type
{
    //short int trace[MAXTRACELEN];
    short int trace[DSSDTRLEN];
    unsigned short int traceLen;
    int s_fr;
    int s_ba;
    unsigned long long int ts;
};



struct recoil_type
{
    unsigned long long int ts;
    int en;
    int pu;
    float left;
    float right;
    double x;
    int d2t0;
    int d2t1;
    int d2t2;
    int nge;
    long long int geehi[MAXNUMGE];
    unsigned long long int tge[MAXNUMGE];
    int getid[MAXNUMGE];
    int traceLen;
    short int trace_fr[DSSDTRLEN];
    short int trace_ba[DSSDTRLEN];
    long long int tof;
};

struct decay_type
{
    unsigned long long int ts;
    int en;
    int pu_fr;
    int pu_ba;
    unsigned long long int time;
    int traceLen;
    short int trace_fr[DSSDTRLEN];
    short int trace_ba[DSSDTRLEN];
    int nge;
    long long int geehi[MAXNUMGE];
    unsigned long long int tge[MAXNUMGE];
    int getid[MAXNUMGE];
    int nsi;
    long long int siehi[MAXNUMSI];
    unsigned long long int tsi[MAXNUMSI];
    int sitid[MAXNUMSI];
    int d2t0;
    int d2t1;
    int d2t2;
};


struct chain_type
{
    int s_fr;
    int s_ba;
    recoil_type recoil;
    int ndec;
    decay_type decay[6];          //*4thGen
    int corr_type;                //*26th Apr
};

struct pixel_type
{
    int status;
    chain_type chain;
};


struct clover_type
{
    int nge;
    int tid[MAXNUMGE];
    long long int ehi[MAXNUMGE];
    unsigned long long int tge[MAXNUMGE];
};

struct clover_type clover;

struct chain_type chain;
struct recoil_pu_type recoil_pu[100];
struct recoil_type recoil;
struct decay_type decay;
struct decay_type decay_fr;
struct decay_type decay_ba;
struct pixel_type dssd_corr[NUMFR + 1][NUMBA + 1];


//>>>>>>>>>>>>>>>>>>\\
// RING BUFFER CODE \\

#define RBUFFSIZE 5



// ---------------------------------------------------------
// End of kinematics declarations below, just before histos
// ---------------------------------------------------------

int ncl = 0;
int d_fr_basesample_av[161];
int d_fr_basesample_first[161];

unsigned long long int ts, t_first, t_last, t_firstge;
int CurSubEvNo;
bool first = true;
bool firstge = true;

int RealCount = 0;
int trn1 = 0;
int trn2 = 0;
int trn3 = 0;
int trn4 = 0;
int trn5 = 0;
int trn6 = 0;
int trn7 = 0;
int TestTr1 = 0;
int TestTr2 = 0;
int TestTr3 = 0;
int TestTr4 = 0;
int Tr_fr_fast = 0;
int Tr_ba_fast = 0;
int leTr = 0;
int numDFMA = 0;
int numDGS = 0;
// external parameters 

extern TFile *treef;            //TREES...
extern TTree *tree;             //TREES...

extern PARS Pars;
extern int ng;
extern DGSEVENT DGSEvent[MAXCOINEV];
extern int tlkup[NCHANNELS];
extern int tid[NCHANNELS];
extern int DFMAEvDecompose_v3 (unsigned int *ev, int len, DFMAEVENT * DFMAEvent);
extern DFMAEVENT DFMAEvent[MAXCOINEV];
extern DGSEVENT XAEvent[MAXCOINEV];
extern int XAng;

// ##################
// Histo declarations
// ##################

// 1. Gamma-Ion dT vs Digitiser Energy
double dTgdssd;
TH2F *h2_dTgdssd_ehi;

// -------
// Traces
// -------
TH2F *h2_ring_trace[24];
TH2F *h2_sector_trace[32];

TH2F *h2_Hg_ring_trace[24];
TH2F *h2_Hg_sector_trace[32];
TH2F *h2_Ti_ring_trace[24];
TH2F *h2_Ti_sector_trace[32];

// 2. Sector ID vs Time-Over-Threshold analogue spectrum of trace tail integrals.
// entries comes from integrating the tail from bin 815 to 970 for every trace
TH2F* h2_sect_vs_trace_tail_integ;
// 3. Same but for rings
TH2F* h2_ring_vs_trace_tail_integ;

// 4. Sector ID vs Time-Over-Threshold (TOT) of the traces
TH2F* h2_sect_vs_time_over_thresh;
// 5. Same but for rings
TH2F* h2_ring_vs_time_over_thresh;

// 6. Ring trace E vs Sector trace E
TH2F* h2_ring_trE_vs_sect_trE;

// 7. Hit (r, phi), and number as colz
TH2F* h2_phi_r_hitpat;

// 8. TH1 of delta of timestamps between corresponding sector and ring sub ev's
TH1D* h1_d_TS_frontBack;

// 9. X: delta of fr/ba timestamps, Y: delta of front and back E
TH2F* h2_d_ts_d_E;

// 10. X: delta of fr/ba timestamps, Y: mean of front and back E
TH2F* h2_d_ts_mean_E;

// 11. X: delta of fr/ba timestamps, Y: ring numb
TH2F* h2_d_ts_vs_ring;

// 12. X: delta of fr/ba timestamps, Y: sect numb
TH2F* h2_d_ts_vs_sect;

// 13. TH1 energy spectrum of ring E
TH1D* h1_ringE;

// 14. TH1 energy spectrum of sector E
TH1D* h1_sectE;

// 15. TH1 of n(gammas)
TH1D* h1_ngammas;

// 16.1 TH1 of doppler corrected gammas
TH1D* h1_ehiG_beamDopp;

// 16.2 TH1 of doppler corrected gammas
TH1D* h1_ehiG_targDopp;

// 16.3 TH1 of undoppler corrected gammas
TH1D* h1_ehiG_noDopp;

// 17.1 TH2 of doppler corrected gammas and Gammasphere ID
TH2F* h2_ehiG_beamDopp_GSID;

// 17.1 TH2 of doppler corrected gammas and Gammasphere ID
TH2F* h2_ehiG_targDopp_GSID;

// 18. TH1 of gamma theta (derived from GS ID)
TH1D* h1_gammaTheta;

// 19. TH1 of gamma phi (derived from GS ID)
TH1D* h1_gammaPhi;

// 20.1 TH2 gamma gamma (doppler corrected)
TH2F* h2_gg_beamDopp;

// 20.2 TH2 gamma gamma (doppler corrected)
TH2F* h2_gg_targDopp;

// 21. TH1 of ring hit multiplicity
TH1D* h1_ringMult;

// 22. TH1 of sect hit multiplicity
TH1D* h1_sectMult;

// 23. TH2 of ring mult vs sect mult
TH2F* h2_ringMult_sectMult;

// 24. Sector ID, E TH2 (post GCut, Doppler corrected gamma gate, multiplicity check)
TH2F* h2_sectE_vs_ID_postSort;

// 25. Same as 24 for rings
TH2F* h2_ringE_vs_ID_postSort;

// 25.2 Same as 25 but sector E with ring ID
TH2F* h2_sectE_vs_ringID_postSort;

// 26.1, .2 Ring trace E vs sect tr E (post GCut, Doppler corrected gamma gate, mult check) like hist 6
TH2F* h2_ringE_sectE;
TH2F* h2_ringE_sectE_addback;
TH2F* h2_ringE_sectE_addback_w_good;
TH2F* h2_ringE_sectE_addback_w_good_Egate;
TH2F* h2_ringE_sectE_postSort_gated;
TH2F* h2_ringE_sectE_postSort_PID;

// 27. r,phi hit pattern (post GCut, Doppler corrected gamma gate, mult check) like hist 7
TH2F* h2_hitpat_postSort;

// 35. TH1 of ring hit multiplicity for post sort, like H21
TH1D* h1_ringMult_postSort;

// 36. TH1 of sect hit multiplicity for post sort, like H22
TH1D* h1_sectMult_postSort;

// 37. TH2 of ring mult vs sect mult for post sort, like H23
TH2F* h2_ringMult_sectMult_postSort;

// 38.2  TH1 of delta of timestamps between corresponding sector and ring sub ev's
TH1D* h1_d_TS_frontBack_raw;

// 39. TH1 of delta(TS(gamma,dssd front))
TH1* h1_d_TS_gammaDSSD_postSort;

// 42. TH2 of ring multiplicity vs ring E, post sort
TH2* h2_ringMult_ringE_postSort;

// 43. TH2 of sect mult vs sect E, post sort
TH2* h2_sectMult_sectE_postSort;

// 45. TH2 of hit mult (i.e. n(sub ev)) vs sect E, post sort
TH2* h2_hitMult_sectE_postSort;

// 46.1 TH1 of lab theta(gamma<-->beamLike), post sort
TH1* h1_lab_theta_gamma_beam_postSort;

// 46.2 TH1 of lab theta(gamma<-->targetLike), post sort
TH1* h1_lab_theta_gamma_target_postSort;

// 47.1 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) Dopp, post sort
TH2F* h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort[32];

// 47.2 TH2 of cos(theta(gamma,targetLike)) vs E(gamma) Dopp, post sort
TH2F* h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort[32];

// 47.3 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) Dopp, post sort (SECTOR 3 ONLY)
TH2F* h2_cos_lab_theta_gamma_beam_vs_E_dopp_postSort_Sect3[32];

// 47.4 TH2 of cos(theta(gamma,targetLike)) vs E(gamma) Dopp, post sort (SECTOR 3 ONLY)
TH2F* h2_cos_lab_theta_gamma_target_vs_E_dopp_postSort_Sect3[32];

// 48.1 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) no Dopp, post sort
TH2F* h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort[32];

// 48.2 TH2 of cos(theta(gamma,targetLike)) vs E(gamma) no Dopp, post sort
TH2F* h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort[32];

// 48.3 TH2 of cos(theta(gamma,beamLike)) vs E(gamma) no Dopp, post sort (SECTOR 3 ONLY)
TH2F* h2_cos_lab_theta_gamma_beam_vs_E_NoDopp_postSort_Sect3[32];

// 48.4 TH2 of cos(theta(gamma,targetLike)) vs E(gamma) no Dopp, post sort (SECTOR 3 ONLY)
TH2F* h2_cos_lab_theta_gamma_target_vs_E_NoDopp_postSort_Sect3[32];

// 49, 49.2 TH2 of ring/sect E vs ring ID (not PID gated), post sort
TH2F* h2_ringE_vs_ringID_noPID_postSort;
TH2F* h2_sectE_vs_ringID_noPID_postSort;

// 50.1 .2 TH2 of ring, ringE for events in the unphysical peak in the distribution of theta(gamma, ion) for beam, target
TH2F* h2_ringE_vs_ID_postSort_beam_thetaInvestigation;
TH2F* h2_ringE_vs_ID_postSort_target_thetaInvestigation;

// 51.1 .2 TH2 of sect, sectE for events in the unphysical peak in the distribution of theta(gamma, ion) for beam, target
TH2F* h2_sectE_vs_ID_postSort_beam_thetaInvestigation;
TH2F* h2_sectE_vs_ID_postSort_target_thetaInvestigation;

// 52.1 .2 TH1 gamma spec (doppler corrected) for events in 50.1/.2 and 51.1/.2
TH1D* h1_ehiG_beamDopp_thetaInvestigation;
TH1D* h1_ehiG_targetDopp_thetaInvestigation;

// 53. TH1 of angle between beam and target, post sort
TH1D* h1_lab_theta_beam_target_postSort;

// 54. TH1 of angle between beam and target, post sort
TH1D* h1_lab_theta_beam_target_ggate_postSort;

// 55.1 .2 .3 TH2 of gamma energy vs DSSD ring number (beam Dopp, target Dopp corrected, uncorrected respectively)
TH2F* h2_Egamma_ring_beamDopp_postSort;
TH2F* h2_Egamma_ring_targDopp_postSort;
TH2F* h2_Egamma_ring_noDopp_postSort;

// 56, 57 TH2 of ring# vs ring# (sect# vs sect#) for mult 2 events
TH2F* h2_ring_vs_ring_postSort;
TH2F* h2_sect_vs_sect_postSort;

// 58. Vector of TH2 of RingE vs Ring (PID) for each sector
TH2F* h2_ringE_vs_ringID_postSort_sectorWise[32];
// 58.2 Vector of TH2 of SectE vs Ring (PID) for each sector
TH2F* h2_sectE_vs_ringID_postSort_sectorWise[32];

// 59. Vector of TH1 of beam doppler corrected gamma spec per ring
TH1D* h1_Egamma_beta_beam_per_ring[25];

// 60. Vector of TH1 of target doppler corrected gamma spec per ring
TH1D* h1_Egamma_beta_targ_per_ring[25];

// 61. Ring ID vs Ring ID raw dssd
TH2F* h2_ring_vs_ring_rawDSSD;

// 62. dTheta vs dPhi beam and target
TH2F* h2_dTheta_dPhi_postSort;

// 63. test
// TH2F* h2_PID_test_pre;
// TH2F* h2_PID_test_post;

// 64. Sect E vs ring # PID ( .1 Sn only and .2 Hg only)
TH2F* h2_sectE_vs_ring_PID_postSort_targ;
TH2F* h2_sectE_vs_ring_PID_postSort_beam;

// 65. DSSD Channels before map file
TH1D* h1_dssd_raw_channels;
// 66. DSSD Channels after map file
TH1D* h1_dssd_rings_postMap;
// 67. DSSD Channels after map file
TH1D* h1_dssd_sects_postMap;

// 68. Time random gamma background
TH1D* h1_gamma_time_rand_bg;

// 69. Time random gamma background, beam doppler
TH1D* h1_gamma_time_rand_bg_beamDopp;

// 70. Time random gamma background, targ doppler
TH1D* h1_gamma_time_rand_bg_targDopp;

// 71.a,b,c,d gamma spec, prompt, beam doppler across Gosia bins
TH1D* h1_gamma_prompt_beamDopp_r9_r12;
TH1D* h1_gamma_prompt_beamDopp_r13_r16;
TH1D* h1_gamma_prompt_beamDopp_r17_r20;
TH1D* h1_gamma_prompt_beamDopp_r21_r24;

// 72.a,b,c,d gamma spec, prompt, targ doppler across Gosia bins
TH1D* h1_gamma_prompt_targDopp_r9_r12;
TH1D* h1_gamma_prompt_targDopp_r13_r16;
TH1D* h1_gamma_prompt_targDopp_r17_r20;
TH1D* h1_gamma_prompt_targDopp_r21_r24;

// 73.a,b,c,d gamma spec, time random, beam doppler across Gosia bins
TH1D* h1_gamma_bg_beamDopp_r9_r12;
TH1D* h1_gamma_bg_beamDopp_r13_r16;
TH1D* h1_gamma_bg_beamDopp_r17_r20;
TH1D* h1_gamma_bg_beamDopp_r21_r24;

// 74.a,b,c,d gamma spec, time random, targ doppler across Gosia bins
TH1D* h1_gamma_bg_targDopp_r9_r12;
TH1D* h1_gamma_bg_targDopp_r13_r16;
TH1D* h1_gamma_bg_targDopp_r17_r20;
TH1D* h1_gamma_bg_targDopp_r21_r24;

// 75. dT ring ring for addback debugging
TH1D* h1_dT_ring_ring;

// 76. Sect E vs Sect # for thesis
TH2F* h2_sectE_vs_sectID;
TH2F* h2_ringE_vs_sectID;

// 77. Hit pattern after sorting
TH3F* h3_XYZ_target;
TH3F* h3_XYZ_beam;

// *** Essential for behind-the-scenes
TCutG *eftof, *dTgdssd_gate;
unsigned long long int ts_prev = 0;
float corr_time, corr_time_short;
// ***


// ### Cut declarations ###
TCutG* dssd_cut; // harshest cut from sect vs ring Energies

// Look at secondary loci
TCutG* dssd_sec_blob_cut1;
TCutG* dssd_sec_blob_cut2;

// PID cuts
TCutG* Hg_cut;
TCutG* target_cut;
TCutG* contam_cut;
TCutG* target_EvsE_cut;

TCutG* Ring7_cut;
TCutG* Ring8_cut;
TCutG* Ring9_cut;
TCutG* Ring10_cut;
TCutG* Ring11_cut;
TCutG* Ring12_cut;
TCutG* Ring13_cut;
TCutG* Ring14_cut;
TCutG* Ring15_cut;
TCutG* Ring16_cut;
TCutG* Ring17_cut;
TCutG* Ring18_cut;
TCutG* Ring19_cut;
TCutG* Ring20_cut;
TCutG* Ring21_cut;
TCutG* Ring22_cut;
TCutG* Ring23_cut;

// Sn PID Sectorwise
TCutG* SnSect0Cut;
TCutG* SnSect1Cut;
TCutG* SnSect2Cut;
TCutG* SnSect3Cut;
TCutG* SnSect4Cut;
TCutG* SnSect5Cut;
TCutG* SnSect6Cut;
TCutG* SnSect7Cut;
TCutG* SnSect8Cut;
TCutG* SnSect9Cut;
TCutG* SnSect10Cut;
TCutG* SnSect11Cut;
TCutG* SnSect12Cut;
TCutG* SnSect13Cut;
TCutG* SnSect14Cut;
TCutG* SnSect15Cut;
TCutG* SnSect19Cut;
TCutG* SnSect20Cut;
TCutG* SnSect21Cut;
TCutG* SnSect22Cut;
TCutG* SnSect23Cut;
TCutG* SnSect24Cut;
TCutG* SnSect25Cut;
TCutG* SnSect26Cut;
TCutG* SnSect27Cut;
TCutG* SnSect28Cut;
TCutG* SnSect29Cut;
TCutG* SnSect30Cut;
TCutG* SnSect31Cut;

// Ti PID Sectorwise
TCutG* TiSect0Cut;
TCutG* TiSect1Cut;
TCutG* TiSect2Cut;
TCutG* TiSect3Cut;
TCutG* TiSect4Cut;
TCutG* TiSect5Cut;
TCutG* TiSect6Cut;
TCutG* TiSect7Cut;
TCutG* TiSect8Cut;
TCutG* TiSect9Cut;
TCutG* TiSect10Cut;
TCutG* TiSect11Cut;
TCutG* TiSect12Cut;
TCutG* TiSect13Cut;
TCutG* TiSect14Cut;
TCutG* TiSect15Cut;
TCutG* TiSect19Cut;
TCutG* TiSect20Cut;
TCutG* TiSect21Cut;
TCutG* TiSect22Cut;
TCutG* TiSect23Cut;
TCutG* TiSect24Cut;
TCutG* TiSect25Cut;
TCutG* TiSect26Cut;
TCutG* TiSect27Cut;
TCutG* TiSect28Cut;
TCutG* TiSect29Cut;
TCutG* TiSect30Cut;
TCutG* TiSect31Cut;

// Hg PID Sectorwise
TCutG* HgSect0Cut;
TCutG* HgSect1Cut;
TCutG* HgSect2Cut;
TCutG* HgSect3Cut;
TCutG* HgSect4Cut;
TCutG* HgSect5Cut;
TCutG* HgSect6Cut;
TCutG* HgSect7Cut;
TCutG* HgSect8Cut;
TCutG* HgSect9Cut;
TCutG* HgSect10Cut;
TCutG* HgSect11Cut;
TCutG* HgSect12Cut;
TCutG* HgSect13Cut;
TCutG* HgSect14Cut;
TCutG* HgSect15Cut;
TCutG* HgSect19Cut;
TCutG* HgSect20Cut;
TCutG* HgSect21Cut;
TCutG* HgSect22Cut;
TCutG* HgSect23Cut;
TCutG* HgSect24Cut;
TCutG* HgSect25Cut;
TCutG* HgSect26Cut;
TCutG* HgSect27Cut;
TCutG* HgSect28Cut;
TCutG* HgSect29Cut;
TCutG* HgSect30Cut;
TCutG* HgSect31Cut;

TCutG* RingCutVect[17];
TCutG* SectPIDSnCuts[32];
TCutG* SectPIDHgCuts[32];
TCutG* SectPIDTiCuts[32];

// #############################
// Reaction/kinematics functions
// #############################

//-----------------------------------------------------------------------------------------------------------
double deg_to_rad = M_PI /180.;
GKinematics Initialise(double beamE=EBEAM, double mtarg=TARGETMASS, double mbeam=BEAMMASS){
    /* Input known quantities into GEBSort. To swap the ejectile and recoil for the
    solution(s), swap the masses. Run once to setup numbers needed in later formulas.*/
    
    GKinematics R;
    R.mass_ej = mtarg;
    R.mass_rec = mbeam;

    R.inverse = true;
    R.beamE = beamE;
    // Calculate and populate same numbers as in Catkin
    // Angle independent:
    R.y = BEAMMASS + TARGETMASS;
    R.betac = sqrt(beamE*(beamE+2*BEAMMASS)) / (R.y + beamE);
    R.ecmi = sqrt(R.y * R.y + (2*beamE*TARGETMASS));
    R.ecmf = R.ecmi + R.Q_value - R.y + R.mass_ej + R.mass_rec;
    R.e3cm = (R.ecmf * R.ecmf + (R.mass_ej + R.mass_rec) * (R.mass_ej - R.mass_rec)) / (2*R.ecmf);
    R.beta3c = sqrt(1 - 1/(std::pow((R.e3cm/R.mass_ej),2) ));
    R.y_new = std::pow((R.e3cm/R.mass_ej),2) * (1 - R.betac * R.betac);
    R.c = 1 - R.y_new;
    return R;
}

TVector3 Generate_S3_vector(int ring, int sector){
    /* Input ring and sector numbers from the hit reconstruction.
    Turns them into a ROOT TVector3 for later use */
    
    double z_dist = ZDIST; // mm
    TVector3 vec;
    double mag = sqrt(pow((10.5+ring),2) + pow(z_dist,2)); // ring uses 1 based indexing. 0->10: void, 10->11: guard ring, 11->12: ring 1
    double theta = atan((10.5+ring) / z_dist);
    double phi = sector * (M_PI/16.);
    phi += M_PI; // Turn S3 around 180 deg

    vec.SetMagThetaPhi(mag,theta,phi);
    return vec;
}

GKinematics Calculate_angle_dependent_params(TVector3 vec, GKinematics R, bool inverse){
    /* Input TVector3 from Generate_S3_vector(). Needs to run for every successfully 
    identified target S3Hit to infer the other vector. Everything calculated is stored
    in the GKinematics struct for use later.*/
    
    R.inverse = inverse;
    R.vec1 = vec;
    R.lab_angle_ej = R.vec1.Theta();

    R.cosagl = cosf(R.lab_angle_ej); // cosagl. needs radians. Catkin sticks in deg where possible
    R.b = - R.betac * R.cosagl;
    R.a = R.y_new + R.b * R.b;
    R.d2 = R.b * R.b - R.a * R.c;
    R.b3L1 = (-R.b + sqrt(R.d2)) / R.a;
    R.y_loop = (R.b3L1 * R.cosagl - R.betac) / ((1 - R.betac * R.b3L1 * R.cosagl) *R.beta3c);

    if(std::abs(R.y_loop) <= 1. && (std::abs(R.y_loop) >= -1.)){
        R.y_adj = R.y_loop;
    }
    else R.y_adj = 0;



    // ----- Main section of Catkin -----
    // if(R.b3L1 > 0.0000001) R.cm_angle_ej = R.mass_ej * ((1 / sqrt(1 - R.b3L1 * R.b3L1)) -1.); // ejectile angle

    if(std::abs(R.y_adj-1) < 0.00001){ // c.m. angle
        R.cm_angle_ej = 0;
    }
    else if(std::abs(R.y_adj+1) < 0.00001){
        R.cm_angle_ej = M_PI;
    }
    else{
        R.cm_angle_ej = acosf(R.y_adj);
    }

    R.cm_angle_ej = acosf(R.y_adj);

    R.lab_E_ej = R.mass_ej * ((1 / sqrt(1 - R.b3L1*R.b3L1)) -1); // lab energy

    R.cm_lab_ratio = R.beta3c * (1 + R.b / R.b3L1) / (1 + R.betac * R.beta3c * R.y_adj) / R.b3L1; // cm/lab ratio

    R.lab_E_rec = EBEAM + R.Q_value - R.lab_E_ej; // recoil energy

    R.angl4 = asinf(sqrt( (R.lab_E_ej * (R.lab_E_ej + 2*R.mass_ej)) / (R.lab_E_rec*(R.lab_E_rec + 2*R.mass_rec))) * sinf(R.lab_angle_ej) ); // couldn't calculate this earlier


    if((R.lab_E_ej*(R.lab_E_ej+2*R.mass_ej)*R.cosagl*R.cosagl) > (EBEAM * (EBEAM+2*BEAMMASS)) && (R.lab_angle_ej < (M_PI/2.))){ // recoil angle
        R.lab_angle_rec = M_PI - R.angl4;
    }
    else{
        R.lab_angle_rec = R.angl4;
    }

    // ----- second solution -----
    R.b3L2 = (-R.b - sqrt(R.d2)) / R.a; // determines if there's a 2nd solution

    if(R.b3L2 > 0.0000001){
        R.if_second_solution = true;
        R.lab_E_ej2 = R.mass_ej * ((1 / sqrt(1 - R.b3L2*R.b3L2))-1);
    }

    if(R.if_second_solution == true){
        // Second solution found. Calc remaining values
        R.y_loop2 = (R.b3L2 * R.cosagl - R.betac) / ((1 - R.betac * R.b3L2 * R.cosagl) * R.beta3c);
        if(abs(R.y_loop2) <= 1){
            R.y_adj2 = R.y_loop2;
        }
        else if(abs(R.y_loop2) <= 1.00001){
            // +tive or -tive?
            if(R.y_loop < 0.) R.y_adj2 = -1.;
            if(R.y_loop >= 0.) R.y_adj2 = 1.;
        }

        R.lab_angle_rec2 = R.beamE + R.Q_value - R.lab_angle_ej2;
        R.lab_angle_ej2 = R.lab_angle_ej;

        // 2nd solution ejectile CM angle with error handling
        if(abs(R.y_adj2-1) < 0.000001){
            R.cm_angle_ej2 = 0;
        }
        else if(abs(R.y_adj2+1) < 0.000001){
            R.cm_angle_ej2 = M_PI;
        }
        else{
            R.cm_angle_ej2 = acosf(R.y_adj2);
        }

        R.angl4_2 = asinf(sqrt(R.lab_angle_ej2*(R.lab_angle_ej2+2*R.mass_ej)) / (R.lab_angle_rec2*(R.lab_angle_rec2+2*R.mass_rec)));

        R.cm_lab_ratio2 = abs(R.beta3c * (1+R.b/R.b3L2) / (1 + R.betac * R.beta3c * R.y_adj2) / R.b3L2);

        // 2nd recoil angle
        if((R.lab_angle_ej2*(R.lab_angle_ej2+2*R.mass_ej)*R.cosagl*R.cosagl) > (R.beamE * (R.beamE + 2*BEAMMASS)) && (R.lab_angle_ej < (M_PI/2.))){
            R.lab_angle_rec2 = M_PI - R.angl4_2;
        }
        else{
            R.lab_angle_rec2 = R.angl4_2;
        }
        
        R.lab_E_rec2 = R.beamE + R.Q_value - R.lab_angle_ej2;
    } // if second solution
    
    // Infer 2nd vector
    double v2mag;
    double v2theta;
    double v2phi;

    v2phi = M_PI + R.vec1.Phi();
    v2theta = R.lab_angle_rec;
    v2mag = ZDIST / cosf(v2theta);
    R.vec2.SetMagThetaPhi(v2mag,v2theta,v2phi);

    return R;
}

GKinematics Doppler_correct_Egamma(double Egamma, TVector3 gvec, GKinematics R, bool if_use_second_sol=false){
    /* Calculate cos(theta) between vectors, get beta from pvec, and put it all
    together. Can override and use second solution. CAUTION: no verification 
    that R has good second solution info other than R.if_second_solution*/

    if(if_use_second_sol){ // if you want to use second solution
        if(R.if_second_solution == false){ // but it doesn't exist
            if_use_second_sol = false; // flip the boolean back
            std::cout << "Second solution not present. Defaulting to solution 1." << std::endl;
        }
    }

    TVector3 pvec2 = R.vec2; // infered recoil
    TVector3 pvec1 = R.vec1; // originally detected ejectile
    
    // Copy Gamma-Chico cos function
    // For the recoil
    double ptheta2 = pvec2.Theta();
	double pphi2 = pvec2.Phi();
	double gtheta = gvec.Theta();
	double gphi = gvec.Phi();
	double gccos2;
    gccos2 = (pvec2.Dot(gvec)) / (pvec2.Mag() * gvec.Mag());

    // For the ejectile
    double ptheta1 = pvec1.Theta();
	double pphi1 = pvec1.Phi();
	double gccos;
    gccos = (pvec1.Dot(gvec)) / (pvec1.Mag() * gvec.Mag());

    R.gccos2 = gccos2;
    R.gccos = gccos;

    // Recoil correction should only use the recoil vector and vice versa

    // Calc beta
    // Lorentz first:
    if(if_use_second_sol == false){
        R.lor_rec = (R.lab_E_rec + R.mass_rec) / R.mass_rec;
        R.lor_ej = (R.lab_E_ej + R.mass_ej) / R.mass_ej;
    }
    else{
        R.lor_rec = (R.lab_E_rec2 + R.mass_rec) / R.mass_rec;
        R.lor_ej = (R.lab_E_ej2 + R.mass_ej) / R.mass_ej;
    }
    
    R.beta_rec = sqrt(1 - (1 / (R.lor_rec*R.lor_rec)));
    R.beta_ej = sqrt(1 - (1 / (R.lor_ej*R.lor_ej)));

    // Do correction and output result
    R.E_0_rec = (Egamma * (1 - R.beta_rec * gccos2)) / sqrt(1 - R.beta_rec*R.beta_rec); // rec needs rec-gamma angle
    R.E_0_ej = (Egamma * (1 - R.beta_ej * gccos)) / sqrt(1 - R.beta_ej*R.beta_ej); // ej needs ej-gamma angle

    return R;
}

void print_all_debug(GKinematics R){
    /* Dump everything from the GKinematics object into the terminal*/
    
    std::cout << "\n--- Print all members of GKinematics ---" << std::endl;
    std::cout << "(angles converted into degrees)" << std::endl;
    double deg_to_rad = M_PI / 180.;
    std::cout << "Lab angle (ejec): " << R.lab_angle_ej/deg_to_rad << " (deg)" << std::endl;
    std::cout << "CM angle (ejec): " << R.cm_angle_ej/deg_to_rad << " (deg)" << std::endl;
    std::cout << "Lab energy (ejec): " << R.lab_E_ej << " (MeV)" << std::endl;
    std::cout << "cm/lab ratio: " << R.cm_lab_ratio << std::endl;
    std::cout << "Recoil angle (lab): " << R.lab_angle_rec/deg_to_rad << " (deg)" << std::endl;
    std::cout << "Recoil energy (lab): " << R.lab_E_rec << " (MeV)\n" << std::endl;

    std::cout << "y: " << R.y << std::endl;
    std::cout << "betac: " << R.betac << std::endl;
    std::cout << "ecmi: " << R.ecmi << std::endl;
    std::cout << "ecmf: " << R.ecmf << std::endl;
    std::cout << "e3cm: " << R.e3cm << std::endl;
    std::cout << "beta3c: " << R.beta3c << std::endl;
    std::cout << "y_new: " << R.y_new << std::endl;
    std::cout << "c: " << R.c << '\n' << std::endl;

    std::cout << "cosagl: " << R.cosagl << std::endl;
    std::cout << "b: " << R.b << std::endl;
    std::cout << "a: " << R.a << std::endl;
    std::cout << "d**2: " << R.d2 << std::endl;
    std::cout << "b3L1: " << R.b3L1 << std::endl;
    std::cout << "y_loop: " << R.y_loop << std::endl;
    std::cout << "y_adj: " << R.y_adj << std::endl;
    std::cout << "angl4: " << R.angl4/deg_to_rad << " (deg)" << std::endl;

    if(R.if_second_solution) std::cout << "Second solution?: true" << std::endl;
    else std::cout << "Second solution?: false" << std::endl;

    if(R.if_second_solution){
        std::cout << "b3L2: " << R.b3L2 << std::endl;
        std::cout << "y_loop2: " << R.y_loop2 << std::endl;
        std::cout << "y_adj2: " << R.y_adj2 << std::endl;
        std::cout << "angl4_2: " << R.angl4_2 << std::endl;

        std::cout << "CM angle (ejec): " << R.cm_angle_ej2/deg_to_rad << " (deg)" << std::endl;
        std::cout << "Lab energy (ejec): " << R.lab_E_ej2 << " (MeV)" << std::endl;
        std::cout << "cm/lab ratio: " << R.cm_lab_ratio2 << std::endl;
        std::cout << "Recoil angle (lab): " << R.lab_angle_rec2/deg_to_rad << " (deg)" << std::endl;
        std::cout << "Recoil energy (lab): " << R.lab_E_rec2 << " (MeV)\n" << std::endl;
    }

    std::cout << "\nInput S3 vector" << std::endl;
    std::cout << "Mag: " << R.vec1.Mag() << " (mm)" << std::endl;
    std::cout << "Theta: " << R.vec1.Theta()/deg_to_rad << " (deg)" << std::endl;
    std::cout << "Phi: " << R.vec1.Phi()/deg_to_rad << " (deg)" << std::endl;

    std::cout << "\nCalculated S3 vector" << std::endl;
    std::cout << "Mag: " << R.vec2.Mag() << " (mm)" << std::endl;
    std::cout << "Theta: " << R.vec2.Theta()/deg_to_rad << " (deg)" << std::endl;
    std::cout << "Phi: " << R.vec2.Phi()/deg_to_rad << " (deg)" << std::endl;

    std::cout << "\nDoppler corrected gamma energy" << std::endl;
    std::cout << "theta(gamma-recoil): " << acosf(R.gccos2)/deg_to_rad << " (deg)" << std::endl;
    std::cout << "theta(gamma-ejectile): " << acosf(R.gccos)/deg_to_rad << " (deg)" << std::endl;
    std::cout << "lorentz recoil: " << R.lor_rec << std::endl;
    std::cout << "lorentz ejectile: " << R.lor_ej << std::endl;
    std::cout << "beta recoil: " << R.beta_rec << std::endl;
    std::cout << "beta ejectile: " << R.beta_ej << std::endl;
    std::cout << "E_0 gamma (recoil corrected): " << R.E_0_rec << std::endl;
    std::cout << "E_0 gamma (ejectile corrected): " << R.E_0_ej << std::endl;
}

// -----------------------------------------------------------------------------------------------------------

// Sect/Ring num starts at 1, not 0
double Sect_to_Phi(double s){
    float rads = M_PI/180.;
    return (-6.125 + 11.25*(s))*rads; // detector upside down. Add +180 deg
}

double Ring_to_R(double ri){
    return 10.5 + ri;
}

double gammaPhiWeight(double phi){
	// Return a weight of 1 / nModules applicable to a given value of phi
	// to be applied to nGammas at that phi so angular dist is visible
	double phiDeg = phi * 180./M_PI;
	if(phiDeg < 1.) return 1./4.; // 0 deg, 4 modules
	else if(phiDeg > 13. && phiDeg < 13.3) return 1./1.; // 13.16 deg, 1 mod
	else if(phiDeg > 17. && phiDeg < 19.) return 1./2.; //17.51, 18., 18.49 deg, 2 mods
	else if(phiDeg > 22.5 && phiDeg < 23.) return 1./1.; // 22.84 deg, 1 mod
	else if(phiDeg > 35 && phiDeg < 37.) return 1./5.; // 36 deg, 5 mods
	else if(phiDeg > 48.8 && phiDeg < 49.5) return 1.; // 49.16 deg, 0 mods
	else if(phiDeg > 53. && phiDeg < 55.) return 1./2.; // 53.51, 54., 54.49 deg, 2 mods
	else if(phiDeg > 58.5 && phiDeg < 59.2) return 1./1.; // 58.84 deg, 1 mod
	else if(phiDeg > 71. && phiDeg < 73.) return 1./2.; // 72 deg, 2 mods
	else if(phiDeg > 84.8 && phiDeg < 85.5) return 1./1.; // 85.16 deg, 1 mod
	else if(phiDeg > 89. && phiDeg < 91.) return 1./1.; // 89.51, 90., 90.49 deg, 1 mod
	else if(phiDeg > 94.4 && phiDeg < 95.2) return 1./1.; // 94.89 deg, 1 mod
	else if(phiDeg > 107. && phiDeg < 109.) return 1./4.; // 108 deg, 4 mods
	else if(phiDeg > 120.8 && phiDeg < 121.5) return 1./1.; // 121.16 deg, 1 mod
	else if(phiDeg > 125. && phiDeg < 127.) return 1./3.; // 125.51, 126., 126.49 deg, 3 mods
	else if(phiDeg > 130.4 && phiDeg < 131.2) return 1./1.; // 130.84 deg, 1 mod
	else if(phiDeg > 143. && phiDeg < 145.) return 1./4.; // 144. deg, 4 mods
	else if(phiDeg > 156.8 && phiDeg < 157.5) return 1./1.; // 157.16 deg, 1 mod
	else if(phiDeg > 161. && phiDeg < 163.) return 1./3.; // 161.51, 162., 162.49 deg, 3 mods
	else if(phiDeg > 166.4 && phiDeg < 167.2) return 1.; // 166.84 deg, 0 mods
	else if(phiDeg > 179. && phiDeg < 181.) return 1./3.; // 180. deg, 3 mods
	else if(phiDeg > 192.8 && phiDeg < 193.5) return 1./1.; // 193.16 deg, 1 mod
	else if(phiDeg > 197. && phiDeg < 199.) return 1./3.; // 197.51, 198., 198.49 deg, 3 mods
	else if(phiDeg > 202.5 && phiDeg < 203.2) return 1./1.; // 202.84 deg, 1 mod
	else if(phiDeg > 215. && phiDeg < 217.) return 1./3.; // 216. deg, 3 mods
	else if(phiDeg > 228.8 && phiDeg < 229.5) return 1./1.; // 229.16 deg, 1 mod
	else if(phiDeg > 233. && phiDeg < 235) return 1./3.; // 233.51, 234., 234.49 deg, 3 mods
	else if(phiDeg > 238.5 && phiDeg < 239.2) return 1./1.; // 238.84 deg, 1 mod
	else if(phiDeg > 251. && phiDeg < 253.) return 1./4.; // 252. deg, 4 mods
	else if(phiDeg > 264.8 && phiDeg < 265.5) return 1./1.; // 265.16 deg, 1 mod
	else if(phiDeg > 269. && phiDeg < 271.) return 1.; // 269.51, 270., 270.49 deg, 0 mods
	else if(phiDeg > 274.4 && phiDeg < 275.2) return 1./1.; // 274.84 deg, 1 mod
	else if(phiDeg > 287. && phiDeg < 289.) return 1./2.; // 288. deg, 2 mods
	else if(phiDeg > 300.8 && phiDeg < 301.5) return 1./1.; // 301.16 deg, 1 mod
	else if(phiDeg > 305. && phiDeg < 307.) return 1./2.; // 305.51, 306., 306.49 deg, 2 mods
	else if(phiDeg > 310.5 && phiDeg < 311.2) return 1./1.; // 310.84 deg, 1 mod
	else if(phiDeg > 323. && phiDeg < 325.) return 1./5.; // 324. deg, 5 mods
	else if(phiDeg > 336.8 && phiDeg < 337.5) return 1./1.; // 337.16 deg, 1 mod
	else if(phiDeg > 341. && phiDeg < 343.) return 1./3.; // 341.51, 342., 342.49 deg, 3 mods
	else if(phiDeg > 346.5 && phiDeg < 347.2) return 1./1.; // 346.84 deg, 1 mod
	else if(phiDeg > 358.) return 1.; // 360. deg, 0 mods
	else std::cout << "error" << std::endl;
}

double gammaThetaWeight(double theta){
	// Return a weight of 1 / nModules applicable to a given value of theta
	// to be applied to nGammas at that theta so angular dist is visible
	double thetaDeg = theta * 180/M_PI;
	if(thetaDeg > 17. && thetaDeg < 18.) return 1.; // 17.275 deg, 0 modules
	else if(thetaDeg > 31. && thetaDeg < 32.) return 1./1.; // 31.717 deg, 1 mod
	else if(thetaDeg > 37. && thetaDeg < 38.) return 1./1.; // 37.377 deg, 1 mod
	else if(thetaDeg > 49. && thetaDeg < 51.) return 1./8.; // 50.065 deg, 8 mods
	else if(thetaDeg > 57. && thetaDeg < 59.) return 1./4.; // 58.283 deg, 4 mods
	else if(thetaDeg > 69. && thetaDeg < 71.) return 1./7.; // 69.82 deg, 7 mods
	else if(thetaDeg > 78. && thetaDeg < 80.) return 1./3.; // 79.188 deg, 3 mods
	else if(thetaDeg > 80.4 && thetaDeg < 81.) return 1./4.; // 80.71 deg, 4 mods
	else if(thetaDeg > 89. && thetaDeg < 91.) return 1./8.; // 90. deg, 8 mods
	else if(thetaDeg > 99. && thetaDeg < 99.8) return 1./3.; // 99.29 deg, 3 mods
	else if(thetaDeg > 100. && thetaDeg < 101.) return 1./2.; // 100.812 deg, 2 mods
	else if(thetaDeg > 109. && thetaDeg < 111.) return 1./7.; // 110.18 deg, 7 mods
	else if(thetaDeg > 121. && thetaDeg < 122.) return 1./5.; // 121.717 deg, 5 mods
	else if(thetaDeg > 129. && thetaDeg < 130.2) return 1./10.; // 129.935 deg, 10 mods
	else if(thetaDeg > 142. && thetaDeg < 143.) return 1./5.; // 142.623 deg, 5 mods
	else if(thetaDeg > 147.8 && thetaDeg < 149.) return 1./4.; // 148.283 deg, 4 mods
	else if(thetaDeg > 162. && thetaDeg < 163.) return 1./4.; // 162.725 deg, 4 mods
	else std::cout << "error" << std::endl;
}

int DSSDRemap(int chnl){
	int output = 0;
	if(chnl == 6) chnl = 6; // no change
	else if(chnl == 7) output = 7;
	else if(chnl == 8) output = 8; // dead ring anyway
	else if(chnl == 9) output = 13;
	else if(chnl == 10) output = 9;
	else if(chnl == 11) output = 10;
	else if(chnl == 12) output = 14;
	else if(chnl == 13) output = 15;
	else if(chnl == 14) output = 19;
	else if(chnl == 15) output = 20;
	else if(chnl == 16) output = 16;
	else if(chnl == 17) output = 11;
	else if(chnl == 18) output = 17;
	else if(chnl == 19) output = 12;
	else if(chnl == 20) output = 18;
	else if(chnl == 21) output = 21;
	else if(chnl == 22) output = 22;
	else if(chnl == 23) output = 23;
	else if(chnl == 24) output = 24; // dead ring
	else output = chnl; // inner rings I don't care about
	return output;
}