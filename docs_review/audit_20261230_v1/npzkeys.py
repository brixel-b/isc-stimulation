import numpy as np, sys
Z=np.load(sys.argv[1]); 
for k in Z.files: a=Z[k]; print(k, a.dtype, a.shape, a if a.size<4 else "")
