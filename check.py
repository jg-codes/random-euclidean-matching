"""Non-rigorous NumPy cross-check. Does not import either certification module."""

import numpy as np


def outside(d, r, h):
    # Direct two-ball lens formula, normalized by unit ball volume.
    if d == 2:
        t = 0.5 * (1 + r + h)
        k = 2 * np.sqrt(t * (t - 1) * (t - r) * (t - h))
        overlap = (
            np.arccos((1 + r * r - h * h) / (2 * r))
            + h * h * np.arccos((r * r + h * h - 1) / (2 * r * h))
            - k
        )
        return h * h - overlap / np.pi
    return h**3 - (1 + h - r) ** 2 * (r * r + 2 * r * (1 + h) - 3 * (1 - h) ** 2) / (
        16 * r
    )


def repeat(d, n, m, stronger=False):
    a, B = (0.85, 0.5) if d == 2 else (0.7, 0.26)
    terms = []
    for i in range(1, n):
        x, z = i * B / n, (i + 1) * B / n
        b, c = 1 - x / a, 1 - z / a
        W = outside(d, 1, c)
        u=1+b*np.arange(257)/256
        D=np.arccos((1+u[:-1]**2-b**2)/(2*u[:-1]))
        moment=D**2/np.pi if d==2 else np.sin(D)-D*np.cos(D)
        turn=np.dot(np.diff(u**d),moment)/(4*np.pi*W)
        if d == 2:
            knots = 1 + x / (1 - a) * np.linspace(0, 1, m + 1) ** 2
        else:
            knots = np.linspace(1, 1 + x / (1 - a), i + 1)
        measure = np.diff(knots**d) / d
        r = knots[1:]
        h = (r - (1 - a + x)) / a
        V = outside(d, r, h)
        u = (1 + r * r - h * h) / (2 * r)
        if d == 2:
            t = np.sqrt(np.maximum(1, r * r - h * h))
            angle = np.arccos((r * r + t * t - h * h) / (2 * r * t)) / np.pi
            A = np.maximum(0, 1 - turn - angle[:, None] * 0.5 - angle[None, :]) ** 2
            F = 1 - 4 * np.arcsin(c / 2) / np.pi
        else:
            F = 1 - (1.5 if stronger else 1) * c * c / 4
            angle = np.arccos(u)
            disc = np.sin(angle) * (turn if stronger else b/9)
            A = np.outer(np.maximum(0, (1 + u) / 2 - disc), np.maximum(0, u - disc))
        T = 1 + np.add.outer(V, V) + F * (r[:, None] ** d - 1)
        M = (
            np.outer(measure, measure)
            * A
            * (T ** (-3 - 1 / d) - (T + W) ** (-3 - 1 / d))
        )
        terms.append(np.triu(M, 1).sum() + np.trace(M) / 2)
    return (d + 1) * (2 * d + 1) * B / n * sum(terms)


if __name__ == "__main__":
    print(np.__version__)
    for d, n, m in [(2, 270, 180), (3, 160, 0), (3, 320, 0)]:
        print(d, n, m, repeat(d, n, m))
    print("spatial packing", repeat(3, 320, 0, stronger=True))
