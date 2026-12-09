# all cases: X1, X2, X3, deg q = 5..8 (logs/prove.log); about 2 minutes, one thread, below 1 GB.   usage: WORK=scratch_folder sh run_all.sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
P="python3 prove.py"
$P X1 5 2,2,2,2 'n2^2*w1*b*w2^2*w3^2'
$P X1 6 2,2,2,4 'n2^2*w1*b*w2^2*w3^4'
$P X1 7 2,2,2,6 'n2^2*w1*b*w2^2*w3^6'
$P X1 8 2,2,3,8 'n2^2*w1*b*w2^3*w3^8'
$P X2 5 2,2,1,0 'n2^2*w1*f*w2'
$P X2 6 2,2,1,0 'n2^2*w1*f*w2'
$P X2 7 2,2,1,0 'n2^2*w1*f*w2'
$P X2 8 2,2,2,0 'n2^2*w1*f*w2^2'
$P X3 5 2,2,2,2 'n2^2*w1*f*w2^2*w3^2'
$P X3 6 2,2,2,6 'n2^2*w1*f*w2^2*w3^6'
$P X3 7 2,2,2,10 'n2^2*w1*f*w2^2*w3^10'
$P X3 8 2,2,3,10 'n2^2*w1*f*w2^3*w3^10'
