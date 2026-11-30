LAMMPS (22 Jul 2025 - Update 6)
OMP_NUM_THREADS environment is not set. Defaulting to 1 thread.
  using 1 OpenMP thread(s) per MPI task
# Phase 47: equilibrate a film over a tethered brush between WCA walls at T = 1 (Phase 3a protocol, anchors held fixed).
# Usage: lmp -in in.brush_equil -var tag g20_s1 -var seed 4929 -var nsteps 2000000
variable        tag     index g20_s1
variable        seed    index 4929
variable        nsteps  index 2000000
units           lj
atom_style      bond
boundary        p p f
read_data       data/brush_${tag}.data
read_data       data/brush_g20_s1.data
Reading data file ...
  orthogonal box = (0 0 0) to (30 30 10.266013)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  6400 atoms
  scanning bonds ...
  1 = max bonds/atom
  orthogonal box = (0 0 0) to (30 30 10.266013)
  1 by 1 by 1 MPI processor grid
  reading bonds ...
  6218 bonds
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        0        0       
  special bond factors coul:  0        0        0       
     2 = max # of 1-2 neighbors
     2 = max # of 1-3 neighbors
     4 = max # of 1-4 neighbors
     6 = max # of special neighbors
  special bonds CPU = 0.002 seconds
  read_data CPU = 0.039 seconds
bond_style      fene
bond_coeff      1 30.0 1.5 1.0 1.0
special_bonds   fene
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        1        1       
  special bond factors coul:  0        1        1       
     2 = max # of 1-2 neighbors
     6 = max # of special neighbors
  special bonds CPU = 0.001 seconds
group           anc  type 3
90 atoms in group anc
group           brush type 4
1710 atoms in group brush
group           film type 1
4600 atoms in group film
group           mob  subtract all anc
6310 atoms in group mob
neighbor        0.4 bin
neigh_modify    every 1 delay 0 check yes exclude type 3 3
comm_modify     cutoff 2.0
velocity        anc set 0 0 0
fix             walls mob wall/lj126 zlo EDGE 1.0 1.0 1.12246 zhi EDGE 1.0 1.0 1.12246
compute         tm mob temp
# brush height (mean z of brush beads) and film bottom (mean z of the lowest-10 % proxy: mean z of film) to check stationarity
variable        zb  equal xcm(brush,z)
variable        zf  equal xcm(film,z)
thermo_style    custom step temp press pe ebond v_zb v_zf
thermo_modify   temp tm flush yes
WARNING: Temperature for thermo pressure is not for group all (src/thermo.cpp:569)
thermo          10000
pair_style      soft 1.12246
pair_coeff      * * 0.0
variable        Aa equal ramp(1.0,60.0)
fix             push all adapt 1 pair soft a * * v_Aa
velocity        mob create 1.0 ${seed} dist gaussian
velocity        mob create 1.0 4929 dist gaussian
fix             nve mob nve/limit 0.05
fix             lang mob langevin 1.0 1.0 1.0 ${seed}
fix             lang mob langevin 1.0 1.0 1.0 4929
timestep        0.005
run             40000
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 1.52246
  ghost atom cutoff = 2
  binsize = 0.76123, bins = 40 40 14
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair soft, perpetual
      attributes: half, newton on
      pair build: half/bin/newton
      stencil: half/bin/3d
      bin: standard
Per MPI rank memory allocation (min/avg/max) = 4.811 | 4.811 | 4.811 Mbytes
   Step          Temp          Press          PotEng         E_bond          v_zb           v_zf     
         0   1              1.4323482e+09  5.1695494e+08  5.1695494e+08  2.5709325      5.0496194    
WARNING: FENE bond too long: 8 1169 1170 1.4233409795895011 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 6116 6117 1.4610093301693954 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 1232 1233 1.43870262954659 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 375 376 1.46634557960867 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 1448 1449 1.4305318159478984 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 1704 1705 1.4549135030154867 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 2404 2405 1.4322044135942005 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 171 172 1.4400863379653044 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 1644 1645 1.4254382805647487 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 3807 3808 1.4655975843465308 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 1169 1170 1.474402498036239 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 2321 2322 1.4275342508238242 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 2324 2325 1.443580005392984 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4575 4576 1.4525072244335928 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 468 469 1.4469920935561695 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 2817 2818 1.4581978821062154 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 652 653 1.4669169865257798 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 2894 2895 1.464407387274624 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 3127 3128 1.4285660721467333 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 274 275 1.4306494516364328 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4383 4384 1.4293299180957415 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 5419 5420 1.458538562598054 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 2992 2993 1.4325289005812818 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 6078 6079 1.4289760344650648 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 3210 3211 1.4650026667381455 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 1959 1960 1.440749616358665 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4010 4011 1.4486597704436632 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4413 4414 1.4467891996072206 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 5411 5412 1.428727149338815 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4525 4526 1.4615809400645305 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 5481 5482 1.4597273010648921 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4421 4422 1.446618705617321 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4549 4550 1.4382545231192991 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 9 4679 4680 1.441672751866294 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 84 85 1.4549502263979603 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 592 593 1.4236424736119704 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 6116 6117 1.4751807886974517 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1232 1233 1.4680531173520661 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1576 1577 1.4266219747588964 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 375 376 1.4885016372844386 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1448 1449 1.4483721499237379 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1704 1705 1.4861293199010173 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 3686 3687 1.4475506582461644 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2404 2405 1.455780875722429 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 176 177 1.4277800852699893 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 171 172 1.4740443397621066 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 6379 6380 1.4435204104068309 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1644 1645 1.4385239438383768 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 3807 3808 1.491453120502805 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1169 1170 1.5027646030212425 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 926 927 1.4377090577480873 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2321 2322 1.469242226697919 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 3601 3602 1.4410189466744148 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 930 931 1.4549055378557088 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2324 2325 1.468175723639356 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4575 4576 1.4750150593511875 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 468 469 1.4720129838098406 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 3713 3714 1.4255002242709445 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2817 2818 1.4819970968937148 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 652 653 1.492843331168563 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1467 1468 1.4361131501834101 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1464 1465 1.447472801543041 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1209 1210 1.4580556085284768 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 685 686 1.4313108134967198 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1266 1267 1.4423068772782517 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2894 2895 1.4820423168339893 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 3127 3128 1.4573435603270848 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 274 275 1.4443398946157995 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4601 4602 1.460120522957272 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4383 4384 1.4435274905284072 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 5419 5420 1.4945051319719571 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4516 4517 1.4233899025300372 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2992 2993 1.4566877037587622 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 6078 6079 1.4751160652945772 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 3210 3211 1.4972169486845077 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 1959 1960 1.4574920743846247 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2263 2264 1.433418054483091 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4010 4011 1.470328550627525 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2631 2632 1.4335037404066044 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4413 4414 1.4809201053092826 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 5411 5412 1.4457603890164286 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4525 4526 1.4808498748362608 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 5481 5482 1.4785007487013277 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4421 4422 1.4770820434920715 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 2780 2781 1.429896436952668 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4549 4550 1.4857872342662521 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 10 4679 4680 1.4639889858615278 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 84 85 1.4957823338133152 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 4321 4322 1.43497952262 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 592 593 1.4594056808232454 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 6116 6117 1.4663450221940149 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 1232 1233 1.4731606874752718 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 1576 1577 1.4561924255517076 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 375 376 1.4878078222069384 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 1448 1449 1.441702783147837 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 1704 1705 1.49562877918284 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 3686 3687 1.4674559940703134 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 766 767 1.425259842502105 (src/MOLECULE/bond_fene.cpp:89)
WARNING: FENE bond too long: 11 2404 2405 1.4566698889032166 (src/MOLECULE/bond_fene.cpp:89)
WARNING: Too many warnings: 369 vs 100. All future warnings will be suppressed
     10000   0.99655263     2.7834833      20.652151      20.125049      3.005472       5.9646127    
     20000   1.0249399      3.5499698      20.552597      20.111687      2.9751817      5.9756427    
     30000   0.99031996     3.9939776      20.501207      20.101529      2.9770601      5.9847172    
     40000   0.97982978     4.3248943      20.478568      20.104049      2.9550472      5.9753233    
Loop time of 66.9824 on 1 procs for 40000 steps with 6400 atoms

Performance: 257978.150 tau/day, 597.172 timesteps/s, 3.822 Matom-step/s
93.8% CPU use with 1 MPI tasks x 1 OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 22.822     | 22.822     | 22.822     |   0.0 | 34.07
Bond    | 8.9642     | 8.9642     | 8.9642     |   0.0 | 13.38
Neigh   | 18.587     | 18.587     | 18.587     |   0.0 | 27.75
Comm    | 0.97092    | 0.97092    | 0.97092    |   0.0 |  1.45
Output  | 0.0011823  | 0.0011823  | 0.0011823  |   0.0 |  0.00
Modify  | 14.368     | 14.368     | 14.368     |   0.0 | 21.45
Other   |            | 1.269      |            |       |  1.89

Nlocal:           6400 ave        6400 max        6400 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           1819 ave        1819 max        1819 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          27331 ave       27331 max       27331 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 27331
Ave neighs/atom = 4.2704688
Ave special neighs/atom = 1.943125
Neighbor list builds = 4143
Dangerous builds = 0
unfix           push
unfix           nve
unfix           lang
pair_style      lj/cut 1.12246
pair_modify     shift yes
pair_coeff      * * 1.0 1.0 1.12246
fix             nve mob nve
fix             lang mob langevin 1.0 1.0 2.0 ${seed}
fix             lang mob langevin 1.0 1.0 2.0 4929
timestep        0.01
reset_timestep  0
fix             hb all ave/time 100 100 10000 v_zb v_zf file data/hb_${tag}.dat
fix             hb all ave/time 100 100 10000 v_zb v_zf file data/hb_g20_s1.dat
run             ${nsteps}
run             20000
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 1.52246
  ghost atom cutoff = 2
  binsize = 0.76123, bins = 40 40 14
  1 neighbor lists, perpetual/occasional/extra = 1 0 0
  (1) pair lj/cut, perpetual
      attributes: half, newton on
      pair build: half/bin/newton
      stencil: half/bin/3d
      bin: standard
Per MPI rank memory allocation (min/avg/max) = 4.81 | 4.81 | 4.81 Mbytes
   Step          Temp          Press          PotEng         E_bond          v_zb           v_zf     
         0   0.97982978     1.9851598      20.183136      20.104049      2.9550472      5.9753233    
     10000   0.9940789      3.1160637      20.466718      20.130177      2.9303558      6.0036598    
     20000   1.0074235      2.991117       20.464035      20.127556      2.8914254      5.9899218    
Loop time of 33.2276 on 1 procs for 20000 steps with 6400 atoms

Performance: 520050.111 tau/day, 601.910 timesteps/s, 3.852 Matom-step/s
94.0% CPU use with 1 MPI tasks x 1 OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 5.4553     | 5.4553     | 5.4553     |   0.0 | 16.42
Bond    | 2.1247     | 2.1247     | 2.1247     |   0.0 |  6.39
Neigh   | 17.743     | 17.743     | 17.743     |   0.0 | 53.40
Comm    | 0.67912    | 0.67912    | 0.67912    |   0.0 |  2.04
Output  | 0.00037629 | 0.00037629 | 0.00037629 |   0.0 |  0.00
Modify  | 6.6061     | 6.6061     | 6.6061     |   0.0 | 19.88
Other   |            | 0.6186     |            |       |  1.86

Nlocal:           6400 ave        6400 max        6400 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           1831 ave        1831 max        1831 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:          26858 ave       26858 max       26858 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 26858
Ave neighs/atom = 4.1965625
Ave special neighs/atom = 1.943125
Neighbor list builds = 3991
Dangerous builds = 0
write_data      data/equil_${tag}.data
write_data      data/equil_g20_s1.data
System init for write_data ...
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
Total wall time: 0:01:40
