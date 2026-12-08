from front20 import run20,here,D
from join21 import build
from predictor23 import encode
from pathlib import Path
import json,sys
blocks,detail,V=run20()
L,B,marks=blocks
opening=(('0.538449','0.771502','0.366337','0.105871','-0.194187'),False,('w','p','w','p'))
adj=build(lambda:detail,marks,True,opening,[f for o,x,f in D['stages']])
Path(sys.argv[1]).write_text(json.dumps(encode([adj,L,B,marks])))
