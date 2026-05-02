# -------------------------------------------------------------------------------
# Monotonic stress-strain envelopes for ZBH paper style comparison
# -------------------------------------------------------------------------------
# units: N, mm, MPa

proc runMaterialCase {caseName materialTag} {
    global dStrain numSteps

    wipe
    model BasicBuilder -ndm 1 -ndf 1

    node 1 0.0
    node 2 0.0
    fix 1 1

    element zeroLength 1 1 2 -mat $materialTag -dir 1

    recorder Element -file "${caseName}.out" -ele 1 force
    recorder Node -file "${caseName}_strain.out" -node 2 -dof 1 disp

    timeSeries Linear 1
    pattern Plain 1 1 {
        load 2 -1.0
    }

    constraints Plain
    numberer Plain
    system BandGeneral
    test NormDispIncr 1.0e-8 100
    algorithm Newton
    integrator DisplacementControl 2 1 $dStrain
    analysis Static

    set ok [analyze $numSteps]
    puts "$caseName analyze result: $ok"
}

# -------------------
# Material parameters
# -------------------
# Use variable tags instead of fixed integers.
set IDmsm      1
set IDsm       2
set IDmander   3
set IDpopovics 4

# Parameters chosen to match the Fig. 2 style envelope.
set fc0   -30.0
set ec0   -0.002
set Ec    27386.0

set fyt   450.0
set Est   200000.0
set eults 0.10
set dst   10.0

set Ef    90000.0
set fultf 900.0
set eff   1.0

set D     200.0
set c     25.0
set s     60.0
set tf    0.50

set nbars 6
set dsl   7.0
set opt_steel 1.0

set As_t  [expr 0.25 * 3.1416 * $dst * $dst]
set Ds    [expr $D - 2.0 * $c]
set As_l  [expr $nbars * 0.25 * 3.1416 * $dsl * $dsl]
set eultf [expr $eff * $fultf / $Ef]

set dStrain -0.00005
set numSteps 800

# mSM model (FRP + steel)
uniaxialMaterial ConcreteZBH_smoothed $IDmsm \
    $fc0 $ec0 $Ec $Est $fyt $eults $s $As_t \
    $Ef $eultf $tf $D $Ds $As_l 1.0 1.0 1.0 $opt_steel

# SM model (FRP)
uniaxialMaterial ConcreteZBH_smoothed $IDsm \
    $fc0 $ec0 $Ec $Est 0.0 $eults $s $As_t \
    $Ef $eultf $tf $D $Ds 0.0 1.0 1.0 1.0 0.0

# Mander (steel)
uniaxialMaterial Concrete01 $IDmander -39.0 -0.004 0.0 -0.012

# Popovics-Saenz (unconfined)
uniaxialMaterial Concrete01 $IDpopovics -32.0 -0.002 0.0 -0.008

foreach file {
    msm.out msm_strain.out
    sm.out sm_strain.out
    mander.out mander_strain.out
    popovics.out popovics_strain.out
} {
    if {[file exists $file]} {
        file delete -force $file
    }
}

runMaterialCase msm $IDmsm
runMaterialCase sm $IDsm
runMaterialCase mander $IDmander
runMaterialCase popovics $IDpopovics

puts "Stress-strain curves generated"
