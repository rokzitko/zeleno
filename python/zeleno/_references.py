"""Small independent many-body references for the offline validation suite (NumPy only)."""
import numpy as np


def destruction(k, orbitals):
    a = np.zeros((2**orbitals,)*2)
    for state in range(len(a)):
        if state & (1 << k):
            parity = (state & ((1 << k)-1)).bit_count()
            a[state ^ (1 << k),state] = (-1)**parity
    return a


def impurity(ed, u, beta, bath=None, pairing=0.):
    """Local spinor (d_up, d_down dagger); put pairing on the last site."""
    count = 2 if bath is None else 4
    c = [destruction(k,count) for k in range(count)]
    n = [a.T@a for a in c]
    h = ed*(n[0]+n[1])+u*n[0]@n[1]
    if bath is not None:
        eb, v = bath
        hop = v*(c[0].T@c[2]+c[1].T@c[3])
        h = h+eb*(n[2]+n[3])+hop+hop.conj().T
    pair = pairing*c[-2].T@c[-1].T
    e, states = np.linalg.eigh(h+pair+pair.conj().T)
    p = np.exp(-beta*(e-e.min()))
    p /= p.sum()
    density = (states*p)@states.conj().T
    occupation = np.trace(density@n[0]).real
    double = np.trace(density@n[0]@n[1]).real
    ops = [states.conj().T@a@states for a in (c[0],c[1].T,u*n[1]@c[0])]
    return e, p, ops, occupation, double


def resolvent(e, p, ops, w):
    """Direct thermal sum over initial states and both operator orderings."""
    g = np.zeros((len(ops),len(ops)),complex)
    for j, prob in enumerate(p):
        particle = np.array([a[j,:] for a in ops])
        hole = np.array([a[:,j] for a in ops])
        g += prob*((particle/(w+e[j]-e))@particle.conj().T
                   +(hole/(w-e[j]+e))@hole.conj().T)
    return g


def falicov_kimball(u, w, t=.5):
    """Physical root q=z-t^2 G, Im q > 0. Hartree shift absorbed."""
    a = u/2
    roots = np.roots([1,-w,t*t-a*a,w*a*a])
    physical = roots[roots.imag > 0]
    if len(physical) != 1:
        raise ArithmeticError("Ambiguous causal root")
    q, = physical
    return q/(q*q-a*a), a*a/q


def second_order(w, u, order=32):
    """Zero-temperature, flat unit band. Integrate both scattering channels on the cube."""
    node, weight = np.polynomial.legendre.leggauss(order)
    x, a = (node+1)/2, weight/2
    transfer = x[:,None,None]+x[None,:,None]+x[None,None,:]
    integrand = 1/(w-transfer)+1/(w+transfer)
    return u*u/8*np.einsum("i,j,k,ijk->",a,a,a,integrand)


def quench(t, h, occupations):
    """Switch on the hopping at t=0 from a diagonal one-particle density matrix."""
    e, v = np.linalg.eigh(h)
    evolution = (v*np.exp(-1j*t[:,None,None]*e))@v.conj().T
    row = evolution[:,0,:]
    return 1j*(row*occupations)@row.conj().T
