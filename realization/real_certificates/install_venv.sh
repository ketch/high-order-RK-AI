#!/bin/bash
# install_venv.sh: Python environment for sos_test.py in ~/rk_realcert/venv (own directory only)
cd ~/rk_realcert
python3 -m venv --system-site-packages venv && venv/bin/pip install --quiet cvxpy clarabel scs sympy && venv/bin/python -c "import cvxpy, clarabel, sympy; print('cvxpy', cvxpy.__version__, cvxpy.installed_solvers())"
