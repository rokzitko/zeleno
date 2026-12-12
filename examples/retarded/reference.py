import numpy as np

def h(x):
    return x*np.log(np.where(x == 0,1,abs(x)))

w = np.arange(-256,385)/128
a = np.maximum(0, np.minimum(1+w,1-w/2))*2/3
r = (2*h(w+1)-3*h(w)+h(w-2))/3
np.savetxt("reference.dat", np.c_[w,a,r,-np.pi*a], header="omega A ReG ImG", fmt="%.16g")
