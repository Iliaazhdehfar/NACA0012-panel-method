from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# Symmetric NACA 0012 geometry (no camber)
def naca0012_geometry(t=0.12, n=120):
    beta = np.linspace(0, np.pi, n//2 + 1)
    x = 0.5 * (1 - np.cos(beta))  # cosine spacing
    yt = 5 * t * (0.2969*np.sqrt(np.maximum(x, 1e-16)) -
                  0.1260*x - 0.3516*x**2 + 0.2843*x**3 - 0.1036*x**4)

    xu, yu = x[::-1], yt[::-1]
    xl, yl = x[1:], -yt[1:]

    X = np.concatenate([xu, xl])
    Y = np.concatenate([yu, yl])
    X = np.append(X, X[0])
    Y = np.append(Y, Y[0])
    return X, Y

# Build the panels
def build_panels(X, Y):
    dx = X[1:] - X[:-1]
    dy = Y[1:] - Y[:-1]
    S = np.hypot(dx, dy)
    phi = np.arctan2(dy, dx)
    xm = 0.5 * (X[:-1] + X[1:])
    ym = 0.5 * (Y[:-1] + Y[1:])
    tx, ty = np.cos(phi), np.sin(phi)
    nx, ny = np.sin(phi), -np.cos(phi)
    return dict(N=len(S), X=X, Y=Y, xm=xm, ym=ym, S=S, phi=phi,
                t_hat=np.column_stack([tx, ty]),
                n_hat=np.column_stack([nx, ny]))

# Velocity induced at point i by a unit source on panel j
def source_panel_velocity(px, py, xj, yj, phi_j, Sj):
    dx, dy = px - xj, py - yj
    xL = dx*np.cos(phi_j) + dy*np.sin(phi_j)
    yL = -dx*np.sin(phi_j) + dy*np.cos(phi_j)
    r1 = np.hypot(xL, yL)
    r2 = np.hypot(xL - Sj, yL)
    theta1 = np.arctan2(yL, xL)
    theta2 = np.arctan2(yL, xL - Sj)
    uL = (1.0/(2*np.pi)) * np.log(r1 / np.maximum(r2, 1e-30))
    vL = (1.0/(2*np.pi)) * (theta2 - theta1)
    ux = uL*np.cos(phi_j) - vL*np.sin(phi_j)
    uy = uL*np.sin(phi_j) + vL*np.cos(phi_j)
    return ux, uy

# Influence matrix A and velocity fields
def build_influence(pan):
    N = pan['N']
    A = np.zeros((N, N))
    VX = np.zeros((N, N))
    VY = np.zeros((N, N))

    for i in range(N):
        px, py = pan['xm'][i], pan['ym'][i]
        for j in range(N):
            ux, uy = source_panel_velocity(px, py, pan['X'][j], pan['Y'][j], pan['phi'][j], pan['S'][j])
            VX[i, j], VY[i, j] = ux, uy
            A[i, j] = ux*pan['n_hat'][i,0] + uy*pan['n_hat'][i,1]
        A[i, i] = 0.5
    return A, VX, VY

# Solve the panel problem
def solve_panel(pan, U_inf=1.0, alpha_deg=0.0):
    alpha = np.deg2rad(alpha_deg)
    Ux, Uy = U_inf*np.cos(alpha), U_inf*np.sin(alpha)
    A, VX, VY = build_influence(pan)
    b = -(Ux*pan['n_hat'][:,0] + Uy*pan['n_hat'][:,1])
    sigma = np.linalg.solve(A, b)
    Vx_ind = VX @ sigma
    Vy_ind = VY @ sigma
    Vt = (Ux*pan['t_hat'][:,0] + Uy*pan['t_hat'][:,1]) + \
         (Vx_ind*pan['t_hat'][:,0] + Vy_ind*pan['t_hat'][:,1])
    Cp = 1.0 - (Vt / U_inf)**2
    return sigma, Vt, Cp

# Run the program
if __name__ == "__main__":
    N = 120
    t = 0.12
    U_inf = 1.0
    alpha_deg = 0.0

    X, Y = naca0012_geometry(t=t, n=N)
    pan = build_panels(X, Y)
    sigma, Vt, Cp = solve_panel(pan, U_inf=U_inf, alpha_deg=alpha_deg)

    x_mid = pan['xm']

    # Plot geometry
    plt.figure()
    plt.plot(X, Y, '-k')
    plt.axis('equal'); plt.grid(True)
    plt.title("NACA 0012 geometry")

    # Plot source strength
    plt.figure()
    plt.plot(x_mid, sigma, '-o')
    plt.grid(True)
    plt.title("Source strength σ")

    # Plot Cp
    plt.figure()
    plt.plot(x_mid, Cp, '-o')
    plt.gca().invert_yaxis()
    plt.grid(True)
    plt.title("Pressure coefficient Cp")
    plt.xlabel("x/c"); plt.ylabel("Cp")
    out = Path(__file__).resolve().parent.parent / "results"
    out.mkdir(exist_ok=True)
    for k, name in enumerate(["geometry", "source_strength", "cp"], 1):
        plt.figure(k).savefig(out / f"{name}.png", dpi=150)
    np.savetxt(out / "cp.csv", np.column_stack([x_mid, pan['ym'], Cp]),
               delimiter=",", header="x_c,y_c,Cp", comments="")
    plt.show()
