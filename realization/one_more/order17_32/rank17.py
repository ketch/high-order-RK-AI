"""rank17.py NAME D DELTA: the rank modulo 2^31-1 with the second elimination program ../order18_35b/rank2.py (numba), for the matrices of prove17.py."""
import os, runpy, prove17
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(prove17.__file__)), '..', 'order18_35b', 'rank2.py'), run_name='__main__')
