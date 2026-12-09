# all 12 exact proofs (logs/prove17.log); about 1 minute, one thread, about 0.6 GB.   usage: WORK=scratch_folder sh run_all.sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
P="python3 prove17.py"
$P Y2 4 2,2,1,0 'n2^2*w1*f*w2'
$P Y2 5 2,2,1,0 'n2^2*w1*f*w2'
$P Y2 6 2,2,1,0 'n2^2*w1*f*w2'
$P Y2 7 2,2,2,0 'n2^2*w1*f*w2^2'
$P Y0 4 2,2,2,0 'n2^2*w1*f*w2^2'
$P Y0 5 2,2,2,0 'n2^2*w1*f*w2^2'
$P Y0 6 2,2,2,0 'n2^2*w1*f*w2^2'
$P Y0 7 2,2,2,0 'n2^2*w1*f*w2^2'
$P Y1 4 2,2,2,2 'n2^2*w1*b*w2^2*w3^2'
$P Y1 5 2,2,2,2 'n2^2*w1*b*w2^2*w3^2'
$P Y1 6 2,2,2,6 'n2^2*w1*b*w2^2*w3^6'
$P Y1 7 2,2,3,8 'n2^2*w1*b*w2^3*w3^8'
