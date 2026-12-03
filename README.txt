--------------
C-Catkin
--------------

Contact: Greg Willmott
gw00431@surrey.ac.uk

Purpose:
Copy the formulae on the main sheet of Catkin to calculate angles and energies of two-body kinematics problems in order to be used for Doppler correction in a sort code (GEBSort)

Structure:
The calculations are split into a series of functions:
	Initialise(): plug in ejectile/recoil mass, beam energy, and calculate parameters that are angle 
        	independent. Variable names are the same as Catkin spreadsheet. All results are saved inside a 
        	custom struct object (GKinematics).
	Generate_S3_vector(): Turn ring and sector channel numbers into a ROOT TVector3. In the sort code the 
	        successful target PID hit (inverse kinematics!) gets run through this.
	
	Calculate_angle_dependent_params(): GKinematics struct object goes in, along with the target TVector3. The 
	        rest of the parameters are calculated, added to the GKinematics, and then the same GKinematics is 
	        output by the function.
						
	Doppler_correct_Egamma(): Take Gamma-ray energy, the TVector3 of the Gamma hit, and the GKinematics and 
	        determine the Cos(theta) between the particle and Gamma vectors. Then calculate Lorentz factor, 
	        which then is turned into beta, and Egamma is returned to its unshifted value. Again, outputs are 
	        stored in the GKinematics object for your use later.
					
	print_all_debug(): Dumps everything to the terminal so you can compare to the original Catkin. All angles 
	        in this code are in rads - Catkin uses degrees mostly and converts to rads when it has to. For this 
	        print out, the angles are converted back into degrees for legibility.
				
	newKinematics(): Follows ROOT macro convention. The 'main' function must share the same name as the file if 
	        you want to use the .x execute function in ROOT.

Included code:

	newKinematics.C
		This is a ROOT macro, acting as a testing space for the functions.
		Execute with:
		$: ROOT
		$: .x newKinematics.C
		
	bin_dfma_200Hg.cc & .hh
		A copy of my GEBSort sort code where the old GReaction kinematics has been taken out, and these functions have been put in their place.
		The functions are in the header file ~line 750.
		Their execution is near the end of the code, after DSSD hit reconstruction and PID. Look for lines 2415 and from 2637 onwards.
		This is an incomplete copy of GEBSort and will not compile and run, but instead serves as an example.
		To line up the predicted S3 hit vectors with reality, a shift of phi = phi + pi was needed.
		
A note on ROOT TVector3:
	The Z axis is the symmetry axis, and phi rotations happen around the XY plane. Zero degrees is in the +x direction, and increasing phi sends it towards the +y direction.
	It's the same as Geant4.
								Z
								^
								|
								|
								|
								|
								|
					X	<---------------0 Y
					
					
	Where Y is coming out of the screen towards you.
