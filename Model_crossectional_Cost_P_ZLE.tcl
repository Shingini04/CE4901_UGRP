
# -------------------------------------------------------------------------------
# Cross section FRP-Confined Circular Reinforced Concrete Column under Eccentric Axial Loading
# -------------------------------------------------------------------------------
# Milan 
# units: N, mm, MPa

#wipe;				# clear memory of all past model definitions

#	Create ModelBuilder (with two-dimensions and 3 DOF/node)
	model BasicBuilder -ndm 2 -ndf 3
	
#set dataDir Data;			# set up name of data directory -- simple
#file mkdir $dataDir; 			# create data directory

# -------------------
# Material definition
# -------------------
set IDconcCore 1; 				# material ID tag -- core concrete
set IDconcCover 2; 				# material ID tag -- cover concrete
set IDreinf 3;

# wipe;
# set fc0 -53.6;
# set ec0 -0.0025;
# set Ec 3.6606e+04;
# set beta 278.0062;
# set fyl 640;
# set Esl 2.0e+05;
# set b 0.01;
# set dsl 12.0;
# set fyt 437.0;
# set Est 2.0e+05;
# set eults 0.1;
# set dst 10.0;
# set Ef 45000.0;
# set fultf 884.6;
# set eff 0.67;
# set D 205.0;
# set c 15.0;
# set s 60.0;
# set tf 0.0001; #1.58
# set nbars 6;
# set ecc 25.0;
# set opt_steel 1;
# set L 462.5;

#set Ec [expr 5000*pow(abs($fc0),0.5)];
set As_t [expr 0.25*3.1416*pow($dst,2)];
set eultf [expr $eff*$fultf/$Ef];
set Ds [expr $D-2*$c];
set n_bars $nbars;
set As_l [expr $n_bars*0.25*3.1416*pow($dsl,2)];
set R [expr $D/2.];

# CONCRETE smoothed - Core  tag fc0, ec0, Ec, Es, fy, eults, s, As_t, Ef, eultf, tf, D, Ds, As_l, kg_f, ks_s, ks_f
#uniaxialMaterial LamTengFRPconcrete $IDconcCore $fc0 $Ec $ec0 -JacketC $tf $Ef $eultf $R 0.0 0.00005 1
uniaxialMaterial ConcreteZBH_smoothed $IDconcCore $fc0 $ec0 $Ec $Est $fyt $eults $s $As_t $Ef $eultf $tf $D $Ds $As_l 1. 1. 1. $opt_steel

#uniaxialMaterial LamTengFRPconcrete 2 $fc0 $Ec $ec0 -JacketC $tf $Ef $eultf $R 0.0 0.00005 1
uniaxialMaterial ConcreteZBH_smoothed $IDconcCover $fc0 $ec0 $Ec $Est 0. $eults $s $As_t $Ef $eultf $tf $D $Ds 0. 1. 1. 1. $opt_steel

#Steel Rebar tag fy E0 b R0 cR1 cR2
uniaxialMaterial Steel02 $IDreinf $fyl $Esl $b 20. 0.925 0.15


#	------------------
#	Section Definition
#	------------------

# Notes
#    The center of the reinforcing bars are placed at the inner radius
#    The core concrete ends at the inner radius (same as reinforcing bars)
#    The reinforcing bars are all the same size
#    The center of the section is at (0,0) in the local axis system
#    Zero degrees is along section y-axis

# section GEOMETRY -------------------------------------------------------------

set DSec $D; 		      # Column Diameter
set coverSec $c;		  # Column cover 
set numBarsSec $n_bars;		  # number of uniformly-distributed longitudinal-reinforcement bars
set barDiam $dsl;
set barAreaSec [expr $As_l/$n_bars];   	# area of longitudinal-reinforcement bars
set SecTag 1;			  # set tag for symmetric section

set ri 0.0;			      # inner radius of the section, only for hollow sections
set ro [expr $DSec/2];	  # overall (outer) radius of the section
set nfCoreR 40;		      # number of radial divisions in the core (number of "rings")
set nfCoreT 40;		      # number of theta divisions in the core (number of "wedges")
set nfCoverR 20;		      # number of radial divisions in the cover
set nfCoverT 40;          # number of theta divisions in the cover

# Define the fiber section
section fiberSec $SecTag  {
	set rc [expr $ro-$coverSec];					                  # Core radius
	set rc_b [expr $ro-$coverSec-$barDiam/2-$dst/2];					      # Radius center rebar
	patch circ $IDconcCore $nfCoreT $nfCoreR 0 0 $ri $rc 0 360;	      # Define the core patch
	patch circ $IDconcCover $nfCoverT $nfCoverR 0 0 $rc $ro 0 360;	  # Define the cover patch
	set theta [expr 360.0/$numBarsSec];		                      # Determine angle increment between bars
	layer circ $IDreinf $numBarsSec $barAreaSec 0 0 $rc_b $theta 360;# Define the reinforcing layer
	# set theta1 [expr 360.0/(2*$numBarsSec)];
	# set theta_final [expr 360.-360.0/(2*$numBarsSec)];
	# layer circ $IDreinf $numBarsSec $barAreaSec 0 0 $rc_b $theta1 $theta_final; # Define the reinforcing layer
}

# ---------------
# Node definition
# ---------------
node 1 0.0 0.0
node 2 0.0 0.0

# ------------------
# Element definition
# ------------------
#                              tag ndI ndJ  secTag
element zeroLengthSection  1   1   2 $SecTag


# ------------
# Constraints
# ------------
# yi DX DY RZ
# Fix all degrees of freedom except axial and bending
fix 1 1 1 1
fix 2 0 1 0

# -----------------------------------------------------------------------------
# Recorders - Shear Force vs. Displacement at the top of the cantilever column.
# -----------------------------------------------------------------------------
recorder Node -file Reaction_const_P.out  -time -node 1 -dof 1 2 3 reaction;
recorder Node -file Disp_const_P.out  -time -node 2 -dof 1 2 3 disp;
recorder Element -file ele1sect1fiber1_cover.out -time -ele 1 section fiber -$ro 0.0 $IDconcCover stressStrain; #COVER compression
recorder Element -file ele1sect1fiber2_rebar.out -time -ele 1 section fiber  $rc_b 0.0 $IDreinf stressStrain; #rebar in tension
recorder Element -file ele1sect1fiber3_core.out -time -ele 1 section fiber -[expr $rc-$dst-$dsl] 0.0 $IDconcCore stressStrain; #core most compressed
# recorder Element -file ele1sect1fiber4_rebar.out -time -ele 1 section fiber  -$rc_b 0.0 $IDreinf stressStrain; # rebar in compression

#recorder Element -file ele1sect1fiber1_step.out -time -ele 1 section fiber -$ro 0.0  stressStrain	

# --------------------
# Load pattern
# Define axial load --------------------
#set P # + Tension, - Compression, N
# # Define the load pattern for the first stage (75% of total load)
# pattern Plain 1 "Linear" {
   # load 2 [expr 0.75*$P] 0.0 0.0
# }

# # Define the load pattern for the second stage (25% of total load)
# pattern Plain 3 "Linear" {
    # load 2 [expr 0.25*$P] 0.0 0.0
# }
# # Define analysis parameters
# set DAxial_first [expr 0.75 / $NstepAxial] ;# Coarser increment for the first stage
# set DAxial_second [expr 0.25 / $NstepAxial] ;# Finer increment for the second stage

	
# # THIS IS WORKING	 
# #set NstepAxial 18000; # 1500 10000
# set DAxial [expr 1./$NstepAxial]; #[expr 1./$NstepAxial] 1e-4 (compression controlled)
# constraints Plain; #Plain	 
# numberer Plain
# system BandGeneral ;	# SparseGeneral BandGeneral Overkill, but may need the pivoting!	 
# test NormDispIncr  1.0e-9 1000; # 1.0e-7 8 1.0e-6 20 NormDispIncr EnergyIncr NormUnbalance
# algorithm NewtonLineSearch; # ModifiedNewton Newton NewtonLineSearch
# integrator LoadControl $DAxial_first;	
# analysis Static;
# # Perform the first stage analysis (75% load)
# set ok_axial_075 [analyze $NstepAxial]
# puts "ok_axial_075 is $ok_axial_075"
# puts "75% axial load analysis performed"

# # Reset time to zero to maintain constant gravity loads
# loadConst -time 0.0

# # Adjust integrator for the second stage (25% load)
# integrator LoadControl $DAxial_second ;# Use finer increment for the second stage

# # Perform the second stage analysis (25% load)
# set ok_axial_025 [analyze $NstepAxial]
# puts "ok_axial_025 is $ok_axial_025"
# puts "25% axial load analysis performed"

# #maintain constant gravity loads and reset time to zero
# loadConst -time 0.0


# ### Axial loading patttern single loading pattern ######
pattern Plain 1 "Linear" {
   #load 2 [expr $P] 0.0 0.0
   load 2 1. 0.0 0.0
}

# # Define analysis parameters
	
# THIS IS WORKING	 
#set NstepAxial 18000; # 1500 10000

# round Pincrement. Opensees changes unrounded load increments 
set DAxial_rounded [expr round($P/($NstepAxial*100))*100];
puts "-----DAxial_rounded is $DAxial_rounded-------"
if {$DAxial_rounded != 0} {
	set numSteps_rounded [expr {int($P/$DAxial_rounded)}]
}
if {$DAxial_rounded != 0} {
	set DAxial_last [expr $P - $DAxial_rounded*$numSteps_rounded];
} else {
	set DAxial_last $P
}
constraints Plain; #Plain	 
numberer Plain
system BandGeneral ;	# SparseGeneral BandGeneral Overkill, but may need the pivoting!	 

set tol_axial 1.0e-6; set testType_axial NormDispIncr
# set tol_axial 1.0e-2; set testType_axial NormUnbalance   
test $testType_axial  $tol_axial 1000; # 1.0e-7 8 1.0e-6 20 NormDispIncr EnergyIncr NormUnbalance
algorithm NewtonLineSearch; # ModifiedNewton Newton NewtonLineSearch
integrator LoadControl $DAxial_rounded;	
analysis Static;

if {$DAxial_rounded != 0} {
	set ok_axial_rounded [analyze $numSteps_rounded];
}

integrator LoadControl $DAxial_last;	
set ok_axial [analyze 1];
puts "-------ok_axial is $ok_axial--------" 

set axialFullyConverged 1; # assume it is fully converged

if {$DAxial_rounded != 0} {
	if {($ok_axial_rounded != 0 || $ok_axial != 0)} {
		puts "-----axial load analysis NOT FULLY converged!------"
		set axialFullyConverged 0; # this mean it did not fully converge
	}
}

if {$axialFullyConverged == 1} {
#maintain constant gravity loads and reset time to zero
loadConst -time 0.0

# Define reference bending moment at 3 dof

set M 1000.0; #1.0

set ControlNodeID	2;              # For more nodes: set ControlNodeID	"2 3 4 etc."
set ControlDOFID	3;               #3

pattern Plain 2 "Linear" {
load 2  0.0 0.0 [expr $M];
	}

# ------------------------------------------------------------------------------
# Main analysis - performed as a number of analyses equal to the number of steps
# ------------------------------------------------------------------------------
# numSteps 30000; #  10000(-1.5e-7 - smoothed) 100000(-1.0e-9), 1000 (1.e-6) 20000(-1.5e-8)
#set Dincr [expr -1.5e-7]; #  -1.0e-7(30000) no strain limit 
constraints Plain
numberer Plain
system BandGeneral;  #BandGeneral SparseGeneral -piv
set Tol 1.e-9;                   # 1.e-7 Convergence Test: tolerance
set maxNumIter 100;    			 #100  20    # Convergence Test: maximum number of iterations that will be performed before "failure to converge" is returned
set printFlag 1;                # Convergence Test: flag used to print information on convergence (optional)        # 1: print information on each step; 
set TestType EnergyIncr ;	     # NormDispIncr Convergence-test type EnergyIncr 
test $TestType $Tol $maxNumIter; #$printFlag; 

# set Tol 1.e-4;                   # 1.e-7 Convergence Test: tolerance
# set TestType RelativeTotalNormDispIncr 
# test $TestType $Tol $maxNumIter; #$printFlag; 

#test EnergyIncr  1.0e-6 6
set algorithmType ModifiedNewton; # ModifiedNewton use Newton's solution algorithm: updates tangent stiffness at every iteration, not good for model 
algorithm $algorithmType;      
set jd 100
set minIncr [expr $Dincr/10];
set maxIncr [expr 2* $Dincr];
# Use displacement control at node 2 for section analysis, dof 1
#integrator DisplacementControl $ControlNodeID $ControlDOFID $Dincr $jd $minIncr $maxIncr
integrator DisplacementControl $ControlNodeID $ControlDOFID $Dincr

analysis Static
set ok [analyze $numSteps];			# this will return zero if no convergence problems were encountered

# # ----------------------------------------------if convergence failure-------------------------
	
if {$ok != 0} {  
	# ##if analysis fails, we try some other stuff, performance is slower inside this loop
	set Dstep 0.0; #ratio between current dispalcement and maximum displacement 
	set ok 0
	while {$Dstep <= 1.0 && $ok == 0} {	
	
		set controlDisp [nodeDisp $ControlNodeID $ControlDOFID ];   # current displacement of the node
		set Dstep [expr $controlDisp/$Dincr]
		puts "current displacement is $Dstep" 
		
		set ok [analyze 1 ]  
		# ## (1/3, MG if analysis fails, try reducing step size 
		
		# if {$ok != 0} {
				# puts " --- 1a. Trying Newton with Initial Tangent ..."
				# algorithm Newton -initial
				# set ok [analyze 1]
				# #algorithm $algorithmType
			# }
		
		
		if {$ok != 0} {
			puts " --- 2a. Dincr reduced by 10;"
			
			test NormDispIncr $Tol 1000;
			integrator DisplacementControl  $ControlNodeID  $ControlDOFID [ expr $Dincr/10.] $jd $minIncr $maxIncr;
			set ok [analyze 1 ]
			if {$ok == 0} { 
				# set back to original parameters
				 puts " --- That worked! Fraction analyzed = [expr round($Dstep*1000)/10.]%."
				 test $TestType $Tol $maxNumIter; algorithm $algorithmType;
				 integrator DisplacementControl $ControlNodeID $ControlDOFID $Dincr $jd $minIncr $maxIncr
			 }
		}
		
		if {$ok != 0} { 
			puts " --- 2b. Dincr reduced by 100;"
			 
			test NormDispIncr $Tol 1000;
			integrator DisplacementControl  $ControlNodeID  $ControlDOFID [ expr $Dincr/100.] $jd $minIncr $maxIncr;
			set ok [analyze 1 ]
			if {$ok == 0} { 
				# set back to original parameters
				 puts " --- That worked! Fraction analyzed = [expr round($Dstep*1000)/10.]%."
				 test $TestType $Tol $maxNumIter; algorithm $algorithmType;
				 integrator DisplacementControl $ControlNodeID $ControlDOFID $Dincr $jd $minIncr $maxIncr
			 }
		}
		if {$ok != 0} { 
			puts " --- 2c. Dincr reduced by 1000;"
			
			test NormDispIncr $Tol 1000;
			integrator DisplacementControl  $ControlNodeID  $ControlDOFID [ expr $Dincr/1000.] $jd $minIncr $maxIncr;
			set ok [analyze 1 ]
			if {$ok == 0} { 
				# set back to original parameters
				 puts " --- That worked! Fraction analyzed = [expr round($Dstep*1000)/10.]%."
				 test $TestType $Tol $maxNumIter; algorithm $algorithmType;
				 integrator DisplacementControl $ControlNodeID $ControlDOFID $Dincr $jd $minIncr $maxIncr
			 }
		}
		if {$ok != 0} {
				puts " --- 1c. Trying NewtonLineSearch ..."
				algorithm NewtonLineSearch 0.8 
				set ok [analyze 1]
			if {$ok == 0} { 
				# set back to original parameters
				 puts " --- That worked! Fraction analyzed = [expr round($Dstep*1000)/10.]%."
				 algorithm $algorithmType;
			}
		}
		if {$ok != 0} {
				puts " --- 1a. Trying Newton with Initial Tangent ..."
				algorithm Newton
				set ok [analyze 1]
			if {$ok == 0} { 
				# set back to original parameters
				 puts " --- That worked! Fraction analyzed = [expr round($Dstep*1000)/10.]%."
				 algorithm $algorithmType;
			}
		}

		if {$ok != 0} { puts " --- Nothing worked! Fraction analyzed = [expr round($Dstep*1000)/10.]%.; Stepping out!" }
		
	};	# end while loop
 };      # end if ok !0
puts "ok is $ok"
puts "Analysis performed"
wipe
} else {
	puts "Axial not fully converged. Rest of the analysis NOT performed. Changing NstepAxial."
}