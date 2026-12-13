import numpy as np
import make_plots as mp

def landing_points(n, h, rL, beta, betaP, betaL):
    """P, K, L as (x, z). Origin at the take-off edge, z negative = below."""
    b, bP, bL = np.radians([beta, betaP, betaL])   # degrees -> radians
    K = (n, -h)                                    # K: straight from the definition
    P = (n - rL * (np.sin(bP) - np.sin(b)),        # back along the circle
         -h + rL * (np.cos(b) - np.cos(bP)))       # ...and a bit higher up
    L = (n + rL * (np.sin(b) - np.sin(bL)),        # forward from K
         -h - rL * (np.cos(bL) - np.cos(b)))       # down from K
    return P, K, L


def knoll(x, P, w, betaP):
    Px, Pz = P
    beta0 = betaP / 6
    t0, tP = np.tan(np.radians([beta0, betaP]))
    u = -Pz - w / 40 - Px * t0
    v = Px * (tP - t0)
    r = x / Px
    return -w / 40 - x * t0 - (3 * u - v) * r**2 + (2 * u - v) * r**3


def make_hill(n, h, rL, beta, betaP, betaL, w, r2=100.0):
    """Return hill(X): ground height at any X (origin at the take-off edge)."""
    P, K, L = landing_points(n, h, rL, beta, betaP, betaL)
    b, bL = np.radians([beta, betaL])
    Cx, Cz = n + rL * np.sin(b), -h + rL * np.cos(b)   # centre of the landing circle
    tL = np.tan(bL)
    D = r2 * tL                                        # length of the transition
    zU = L[1] - tL * D / 2                             # height where it becomes flat

    def hill(X):
        X = np.asarray(X, dtype=float)
        knoll_z = knoll(X, P, w, betaP)
        arc_z = Cz - np.sqrt(np.maximum(rL**2 - (X - Cx)**2, 0.0))
        dx = X - L[0]
        trans_z = L[1] - tL * dx + tL / (2 * D) * dx**2
        return np.select([X <= P[0], X <= L[0], X <= L[0] + D],
                         [knoll_z, arc_z, trans_z], default=zU)
    return hill

def fis_params(K, HS, beta, v0_kmh):
    """Public hill numbers -> the six numbers make_hill needs (FIS formulas)."""
    w = K                                    # K-point distance = w
    v0 = v0_kmh / 3.6                        # km/h -> m/s
    vK = 0.68 * v0 + 12.44                   # landing speed at K
    rL = (HS - w) * vK / 1.4                 # radius of the landing circle
    betaL = beta - (1.4 / vK) * (180 / np.pi)
    betaP = beta + 3.0                       # for an 11 deg table
    hn = ((w / 800 + 0.400) + (w / 1000 + 0.480)) / 2   # middle of allowed h/n
    gamma = np.arctan(hn)                    # angle of the straight line T -> K
    n = w * np.cos(gamma) / 1.005
    h = w * np.sin(gamma) / 1.005
    return dict(n=n, h=h, rL=rL, beta=beta, betaP=betaP, betaL=betaL, w=w)


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # FIS worked example: the answers are known
    P, K, L = landing_points(n=78.47, h=43.16, rL=200,
                             beta=33.0, betaP=35.5, betaL=30.23)
    for name, pt in zip("PKL", (P, K, L)):
        print(name, round(pt[0], 2), round(pt[1], 2))

    w = 90
    print("start:", knoll(0, P, w, 35.5))          # should be -2.25
    print("at P :", knoll(P[0], P, w, 35.5))       # should be -38.25
    d = 1e-4
    slope = (knoll(P[0], P, w, 35.5) - knoll(P[0] - d, P, w, 35.5)) / d
    print("slope at P:", slope, "should be", -np.tan(np.radians(35.5)))

    # the whole hill
    hill = make_hill(78.47, 43.16, 200, 33.0, 35.5, 30.23, w=90)
    xs = np.linspace(0, 160, 800)
    plt.plot(xs, hill(xs), label="FIS example hill")
    for name, (x, z) in zip("PKL", (P, K, L)):
        plt.plot(x, z, "o")
        plt.annotate(name, (x, z), xytext=(5, 5), textcoords="offset points")
    plt.axis("equal"); plt.grid(alpha=0.3); plt.legend()
    plt.savefig("figures/hill_example.png", dpi=150)
    print("saved figures/hill_example.png")

    okura = fis_params(K=123, HS=137, beta=34.0, v0_kmh=95)
    for key, val in okura.items():
        print(key, round(val, 2))
        okura_hill = make_hill(**okura)          # the ** unpacks the dict into n=..., h=..., etc.

    # fly the paper's reference jump over the real hill
    ts, path = mp.simulate(mp.make_f(), mp.start_state(0.0), 0.01, okura_hill)
    print("landing on real Okurayama:", round(path[-1, 0], 1), "m horizontal")

    # picture: old guessed hill vs real hill, with the flight
    plt.figure()
    xs = np.linspace(0, 200, 1000)
    plt.plot(xs, mp.hill(xs), "--", color="gray", label="old guessed hill")
    plt.plot(xs, okura_hill(xs), label="Okurayama (FIS profile)")
    plt.plot(path[:, 0], path[:, 1], label="flight")
    plt.axis("equal"); plt.grid(alpha=0.3); plt.legend()
    plt.savefig("figures/hill_okurayama.png", dpi=150)
    print("saved figures/hill_okurayama.png")