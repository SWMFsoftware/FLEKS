"""Linear two-fluid Fourier checks for the FLEKS design. Run with Python + NumPy."""
import numpy as np

# dx = dt = 1. Energy variables per species (sound pressure, velocity),
# then E and B. Wavevector along x, uniform resting plasma, adiabatic modes.
I = np.eye(14)
def cross(b):
    x, y, z = b
    return np.array([[0,z,-y],[-z,0,x],[y,-x,0]])

def symbols(k, sound, light, plasma, gyro, angle, mu=100, viscosity=0.0):
    h = np.zeros_like(I, dtype=complex)
    s = np.zeros_like(h)
    w = np.cos(k/2)
    field = np.array([np.cos(angle),np.sin(angle),0])
    for j, charge, speed in [(0,-1,sound),(4,1/np.sqrt(mu),sound/np.sqrt(mu))]:
        u = slice(j+1,j+4)
        h[j,j+1] = h[j+1,j] = -1j*speed*np.sin(k)
        h[j:j+4,j:j+4] -= viscosity*speed*np.sin(k/2)**4*np.eye(4)
        s[u,u] = np.sign(charge)*gyro*charge**2*cross(field)
        s[u,8:11] = charge*plasma*w*np.eye(3)
        s[8:11,u] = -charge*plasma*w*np.eye(3)
    curl = -2j*light*np.sin(k/2)*cross([1,0,0])
    s[8:11,11:] = curl
    s[11:,8:11] = -curl
    return h,s

def rho(a):
    return np.max(np.abs(np.linalg.eigvals(a)))

def maps(h,s):
    p = np.linalg.inv(I-s/2)
    r = p@h/2
    y = I
    for _ in range(4):
        y = p+r@y
        yield 2*y-I
    yield 2*np.linalg.inv(I-(s+h)/2)-I

def scan():
    for nu in [0.4,0.8,1.2]:
        peak = np.zeros(5)
        defect = contraction = 0.
        growth = np.zeros(2)
        for k in np.linspace(0,np.pi,33):
            for wp in [0,1,10,100]:
                for b in [0,1,10,100]:
                    for angle in [0,np.pi/4,np.pi/2]:
                        h,s = symbols(k,nu,10,wp,b,angle)
                        g = list(maps(h,s))
                        peak = np.maximum(peak,[rho(a) for a in g])
                        growth = np.maximum(growth, [np.linalg.norm(np.linalg.matrix_power(g[2], n), 2)
                                                     for n in (1, 100)])
                        defect = max(defect,np.linalg.norm(g[-1].conj().T@g[-1]-I,2))
                        contraction = max(contraction,np.linalg.norm(np.linalg.solve(I-s/2,h/2),2))
        print(f'sound CFL {nu}: peak rho [1,2,3,4,converged] {peak}, '
              f'max norm R {contraction:.4f}, unitary defect {defect:.2e}')
        print("3 passes, max norm G and G^100", growth)
        assert defect < 1.e-12 and contraction <= nu/2+1.e-12

def order():
    h,s = symbols(0.7,0.4,2,3,1,np.pi/4)
    freq,v = np.linalg.eigh(1j*(s+h))
    exact = (v*np.exp(-1j*freq))@v.conj().T
    prev = None
    for n in [16,32,64,128]:
        err = np.array([np.linalg.norm(np.linalg.matrix_power(a,n)-exact,2)
                        for a in maps(h/n,s/n)])
        print(n,'error',err,'orders',None if prev is None else np.log2(prev/err))
        if n == 128:
            assert np.allclose(np.log2(prev/err),[1,2,2,2,2],atol=.03)
        prev = err

if __name__ == '__main__':
    scan()
    order()
