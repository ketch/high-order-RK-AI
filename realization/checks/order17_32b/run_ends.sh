# run from the root of the repository:  sh realization/checks/order17_32b/run_ends.sh
D=realization/moderate
python3 -B realization/checks/order17_32b/ends17.py cgpt/certify-17-20-23/s47-p20.txt cgpt/certify-17-20-23/s60-p23.txt cgpt/certify-24/s65-p24.txt cgpt/certify-24/s71-p25.txt cgpt/certify-26-27/s76-p26.txt \
 cgpt/certify-26-27/s83-p27.txt cgpt/priority-work/s52-p21.txt cgpt/priority-work/s56-p22.txt $D/explicit12/methods/erk29_94_a.txt $D/explicit12/methods/erk29_95_a.txt $D/explicit12/methods/erk30_100_a.txt \
 $D/explicit12/methods/erk30_101_a.txt $D/explicit13/methods/erk28_88_a.txt $D/explicit13/methods/erk31_107_a.txt $D/explicit20b/methods/s20_47_a.txt $D/explicit20to22/methods/s21_52_a.txt \
 $D/explicit20to22/methods/s21_52_b.txt $D/explicit20to22/methods/s22_56_a.txt $D/explicit6/methods/erk23_61_a.txt $D/explicit7/methods/erk24_65_a.txt $D/explicit8/methods/erk25_71_a.txt \
 $D/explicit8/methods/erk26_76_a.txt $D/explicit8/methods/erk27_83_a.txt $D/explicit8/methods/erk28_89_a.txt $D/explicit9/methods/erk23_60_a.txt
