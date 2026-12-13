"""Export the eight central forms (central.py) as JSON: A[r][i][j] = coefficient list in w (rational strings)."""
import json, sys
from central import central_matrix
A = central_matrix()
json.dump([[[[str(c) for c in A[r][i][j]] for j in range(5)] for i in range(5)] for r in range(8)], open(sys.argv[1], 'w'))
