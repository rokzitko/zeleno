import numpy as np

h = np.array([[.25, .1], [.1, -.25]])
t = np.diag([.5, -.25])
v = np.array([[.5], [0.]])
site = np.block([[h, v], [v.T, np.zeros((1, 1))]])
link = np.diag([.5, -.25, 0.])
system = np.block([[site, link], [link, site]])
with open("reference.dat", "w") as out:
    print("# omega ImG00 ReDelta01 ImDelta01 ImWeiss00", file=out)
    for w in np.loadtxt("input.dat"):
        full = 1j*w*np.eye(6)-system
        g = np.linalg.inv(full)
        d = t@np.linalg.inv(full[3:, 3:])[:2, :2]@t
        weiss = np.linalg.inv(np.delete(np.delete(full, 2, axis=0), 2, axis=1))
        print(w, g[0, 0].imag, d[0, 1].real, d[0, 1].imag, weiss[0, 0].imag, file=out)
