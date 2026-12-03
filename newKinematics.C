#include "TVector3.h"
#include "TMath.h"
#include <math.h>

#define BEAMMASS 186270.82 // MeV/c2 200Hg
// #define TARGETMASS 111780. // MeV/c2 120Sn
#define TARGETMASS 44663.584 // MeV/c2 48Ti
#define EBEAM 780. // Energy post target (Sn from SRIM)
#define ZDIST 63.7 // mm between target and S3 z axis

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

GKinematics Initialise(double beamE=EBEAM, double mtarg=TARGETMASS, double mbeam=BEAMMASS){
    /* Input known quantities into GEBSort. To swap the ejectile and recoil for the
    solution(s), swap the masses. Run once to setup numbers needed in later formulas.
    
    By default scattered beam = recoil, scattered target = ejectile. All members of
    this code are marked _rec or _ej as such.*/
    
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

void newKinematics(){
    GKinematics R = Initialise();
    double deg_to_rad = M_PI / 180.;

    TVector3 target_vec = Generate_S3_vector(1,1); // ring, sector. 1-based idx
    R = Calculate_angle_dependent_params(target_vec, R, true);

    TVector3 test_gamma_vec(0.,0.,-1.);
    R = Doppler_correct_Egamma(363., test_gamma_vec, R);

    print_all_debug(R);
}