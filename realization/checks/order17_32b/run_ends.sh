# run from the root of the repository:  sh realization/checks/order17_32b/run_ends.sh
D=realization/moderate
# removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): erk29_95_a.txt, erk30_101_a.txt, erk23_61_a.txt, erk28_89_a.txt
python3 -B realization/checks/order17_32b/ends17.py search/solutions/s47_p20_cgpt.txt search/solutions/s60_p23_cgpt.txt search/solutions/s65_p24_cgpt.txt search/solutions/s71_p25_cgpt.txt search/solutions/s76_p26_cgpt.txt \
 search/solutions/s83_p27_cgpt.txt search/solutions/s52_p21_cgpt.txt search/solutions/s56_p22_cgpt.txt $D/../../search/solutions/s94_p29_certify29_c29s.txt $D/explicit12/methods/erk29_95_a.txt $D/../../search/solutions/s100_p30_certify30.txt \
 $D/explicit12/methods/erk30_101_a.txt $D/../../search/solutions/s88_p28_exactb28w_1.txt $D/../../search/solutions/s107_p31_exactj31P_94.txt $D/../../search/solutions/s47_p20_cgpt.txt $D/../../search/solutions/s52_p21_realization_a.txt \
 $D/../../search/solutions/s52_p21_realization_b.txt $D/../../search/solutions/s56_p22_realization_a.txt $D/explicit6/methods/erk23_61_a.txt $D/../../search/solutions/s65_p24_cgpt.txt $D/../../search/solutions/s71_p25_cgpt.txt \
 $D/../../search/solutions/s76_p26_cgpt.txt $D/../../search/solutions/s83_p27_cgpt.txt $D/explicit8/methods/erk28_89_a.txt $D/../../search/solutions/s60_p23_cgpt.txt
