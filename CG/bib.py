import numpy as np

def phi_LJ(z, epsilon, sigma):
    """Mean-field LJ potential (integrated over x,y)."""
    z = np.abs(z)
    phi = np.zeros_like(z)
    mask_far = z > sigma
    mask_near = ~mask_far
    phi[mask_far] = 4*np.pi*epsilon*sigma**2 * (
            (1/5)*(sigma/z[mask_far])**10 - 0.5*(sigma/z[mask_far])**4
    )
    phi[mask_near] = -(6*np.pi*epsilon*sigma**2)/5
    return phi


def w_wall(z, epsilon, sigma):
    """Wall-fluid LJ interaction."""
    return 2*np.pi*epsilon * ( (2/45)*(sigma/z)**9 - (1/3)*(sigma/z)**3 )


def external_potential(z, h, epsilon, sigma):
    """Total external potential V_ex(z;h) = w(z) + w(h-z)."""
    return w_wall(z, epsilon, sigma) + w_wall(h - z, epsilon, sigma)


def bulk_mu_and_P(nb, epsilon, sigma, T):
    """
    Simple mean-field bulk μ and pressure for LJ-like fluid.
    Replace with a better EOS as needed.
    """
    kBT = T
    # Ideal part
#    mu_id = kBT * np.log(nb * sigma**3 / (1 - nb*sigma**3))
    mu_id = kBT * (np.log(nb * sigma**3 / (1 - nb*sigma**3))+nb * sigma**3 / (1 - nb*sigma**3)) 
    P_id = nb * kBT / (1 - nb*sigma**3)

    # Mean-field attractive contribution (van der Waals-like)
#    a = 4*np.pi*epsilon*sigma**3/3
    a = 16.*np.pi*epsilon*sigma**3/9.
    mu_att = -2*a*nb
    P_att = -a*nb**2

    return mu_id + mu_att, P_id + P_att


def solve_density_profile(epsilon, sigma, nb, h, T,
                          Nz=4000, max_iter=20000,
                          mix=0.05, tol=1e-6):
    """
    Solve Euler–Lagrange equation using Picard iteration.
    """
    kBT = T
    dz = h / Nz
    z = np.linspace(dz/2, h - dz/2, Nz)

    # Compute bulk quantities
    mu, Pb = bulk_mu_and_P(nb, epsilon, sigma, T)

    print(mu)
    

    # Precompute convolution kernel
    zmat = z[:, None] - z[None, :]
    phi_mat = phi_LJ(zmat, epsilon, sigma)

    # External potential
    Vex = external_potential(z, h, epsilon, sigma)

    # Initial guess: uniform bulk density
    n = np.ones(Nz) * nb

    for it in range(max_iter):

        # Convolution term: ∫ n(z') φ(|z-z'|) dz'
        conv = dz * phi_mat.dot(n)

        # Euler–Lagrange equation:
        # kBT ln[n/(1-nσ^3)] + kBT (nσ^3)/(1-nσ^3) + conv + V_ex = μ
        # Rearranged for n_new:
        num = np.exp((mu - conv - Vex)/kBT)
#        n_new = num / (sigma**3 + num)
        n_new = num*(1.-n*sigma**3)*np.exp(-n*sigma**3/(1.-n*sigma**3))

        # Picard mixing
        n = (1 - mix)*n + mix*n_new

        # Convergence check
        err = np.max(np.abs(n - n_new))
        if err < tol:
            print(f"Converged in {it} iterations.")
            break

    return z, n


# -------------------------------
# Example usage
# -------------------------------
if __name__ == "__main__":
    epsilon = 1.0
    sigma = 1.0
    nb = 0.035        # bulk density
    h = 4.0        # wall separation
    T = 1.1         # temperature (kB T units)

    z, n = solve_density_profile(epsilon, sigma, nb, h, T)
#    print(z, n)
    import matplotlib.pyplot as plt
    plt.plot(z, n)
#    plt.plot(z, Vex)
    plt.xlabel("z")
    plt.ylabel("n(z)")
    plt.title("Equilibrium Density Profile from cDFT")
    plt.show()
