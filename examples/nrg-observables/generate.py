import numpy as np

with open("input.dat","w") as f:
    print("# twist energy mass",file=f)
    for j in range(4):
        x = 2.**(-np.arange(5)-(j+.5)/4)
        p = x/x.sum()
        for e,m in zip(x,p):
            print(j,-e,.6*m,file=f)
            print(j,e,.3*m,file=f)
        print(j,0,.1,file=f)
