import numpy as np
from numpy import linalg as la
from scipy.special import erf


def overlap_integral(alpha: float, R_A: list, beta: float, R_B: list) -> float:
    sum_exponents = alpha + beta
    product_exponents = alpha * beta
    quotient_exponents = product_exponents/sum_exponents
    difference_centers = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    OI = (np.pi/sum_exponents)**1.5 * \
        np.exp(-quotient_exponents*difference_centers**2)
    OI = (4*alpha*beta/np.pi**2)**0.75 * OI
    return OI


def kinetic_energy_integral(alpha: float, R_A: list, beta: float, R_B: list) -> float:
    sum_exponents = alpha + beta
    product_exponents = alpha * beta
    quotient_exponents = product_exponents/sum_exponents
    difference_centers = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    KEI = quotient_exponents*(3-2*quotient_exponents*difference_centers**2)*(
        np.pi/sum_exponents)**1.5*np.exp(-quotient_exponents*difference_centers**2)
    KEI = (4*alpha*beta/np.pi**2)**0.75 * KEI
    return KEI


def nuclear_attraction_integral(alpha: float, R_A: list, beta: float, R_B: list, Z_C: int, R_C: list) -> float:
    def F0(t): return 0.5*(np.pi/t)**0.5*erf(t**0.5)
    sum_exponents = alpha + beta
    product_exponents = alpha * beta
    quotient_exponents = product_exponents/sum_exponents
    difference_centers_AB = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    R_P = (alpha*np.array(R_A, dtype=float)+beta *
           np.array(R_B, dtype=float))/(alpha+beta)
    difference_centers_PC = la.norm(R_P - np.array(R_C, dtype=float))
    difference_centers_PC = np.maximum(
        difference_centers_PC, np.finfo(float).eps)
    NAI = -2*np.pi/sum_exponents*Z_C * \
        np.exp(-quotient_exponents*difference_centers_AB**2) * \
        F0(sum_exponents*difference_centers_PC**2)
    NAI = (4*alpha*beta/np.pi**2)**0.75 * NAI
    return NAI


def two_electron_integral(alpha: float, R_A: list, beta: float, R_B: list, gamma: float, R_C: list, delta: float, R_D: list) -> float:
    def F0(t): return 0.5*(np.pi/t)**0.5*erf(t**0.5)
    sum_exponents_AB = alpha + beta
    product_exponents_AB = alpha * beta
    sum_exponents_CD = gamma + delta
    product_exponents_CD = gamma * delta
    quotient_exponents_AB = product_exponents_AB/sum_exponents_AB
    quotient_exponents_CD = product_exponents_CD/sum_exponents_CD
    sum_all_exponents = sum_exponents_AB + sum_exponents_CD
    difference_centers_AB = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    difference_centers_CD = la.norm(
        np.array(R_C, dtype=float) - np.array(R_D, dtype=float))
    R_P = (alpha*np.array(R_A, dtype=float)+beta *
           np.array(R_B, dtype=float))/(alpha+beta)
    R_Q = (gamma*np.array(R_C, dtype=float)+delta *
           np.array(R_D, dtype=float))/(gamma+delta)
    difference_centers_PQ = la.norm(R_P - R_Q)
    difference_centers_PQ = np.maximum(
        difference_centers_PQ, np.finfo(float).eps)
    TEI = 2*np.pi**2.5/(sum_exponents_AB*sum_exponents_CD*sum_all_exponents**0.5)*np.exp(-quotient_exponents_AB*difference_centers_AB ** 2
                                                                                         - quotient_exponents_CD*difference_centers_CD ** 2)*F0(sum_exponents_AB*sum_exponents_CD/sum_all_exponents*difference_centers_PQ**2)
    TEI = (16*alpha*beta*gamma*delta/np.pi**4)**0.75 * TEI
    return TEI


# print(overlap_integral(1, [0, 0, 0], 1, [0, 0, 0]))

# =========================================================

class SCF_Matrix():
    import numpy as np

    def __init__(self, basis_set, nuclear_coordinates):
        self.basis_set = basis_set
        self.R = nuclear_coordinates

    def cal_S(self):
        S = np.ones((2, 2))
        for ind_row in range(2):
            for ind_col in range(2):
                S_element = 0
                for n in range(3):
                    for m in range(3):
                        S_element += self.basis_set[n, 0]*self.basis_set[m, 0]*overlap_integral(
                            self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col])
                S[ind_row, ind_col] = S_element
        return S

    def cal_T(self):
        T = np.ones((2, 2))
        for ind_row in range(2):
            for ind_col in range(2):
                T_element = 0
                for n in range(3):
                    for m in range(3):
                        T_element += self.basis_set[n, 0]*self.basis_set[m, 0]*kinetic_energy_integral(
                            self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col])
                T[ind_row, ind_col] = T_element
        return T

    def cal_V(self):
        V = np.ones((2, 2))
        for ind_row in range(2):
            for ind_col in range(2):
                V_element = 0
                for n in range(3):
                    for m in range(3):
                        V_element += self.basis_set[n, 0]*self.basis_set[m, 0]*nuclear_attraction_integral(
                            self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col], Z_C=1, R_C=self.R[0])
                        V_element += self.basis_set[n, 0]*self.basis_set[m, 0]*nuclear_attraction_integral(
                            self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col], Z_C=1, R_C=self.R[1])
                V[ind_row, ind_col] = V_element
        return V

    def cal_tei_element(self, mu: int, nu: int, lamda: int, sigma: int):
        tei_element = 0
        for j in range(3):
            for k in range(3):
                for m in range(3):
                    for n in range(3):
                        tei_element += H_sto_3g[j, 0]*H_sto_3g[k, 0]*H_sto_3g[m, 0]*H_sto_3g[n, 0]*two_electron_integral(
                            H_sto_3g[j, 1], R[mu-1], H_sto_3g[k, 1], R[nu-1], H_sto_3g[m, 1], R[lamda-1], H_sto_3g[n, 1], R[sigma-1])
        return tei_element

    def cal_tei(self):
        tei = np.zeros((2, 2, 2, 2))
        d = tei.shape[0]
        for j in range(d):
            for k in range(d):
                for m in range(d):
                    for n in range(d):
                        #
                        tei[j, k, m, n] = self.cal_tei_element(
                            j+1, k+1, m+1, n+1)
        return tei

# =========================================================


def S2X(S):
    D, U = la.eig(S)
    s = np.diag(D)
    s_12 = s.copy()
    s_12 = np.diag(s_12[s_12 != 0] ** -0.5)
    X = U @ s_12
    return X


def C2P(C):
    N = len(C)
    P = np.zeros((N, N))
    for mu in range(N):
        for nu in range(N):
            P_element = 0
            for a in range(int(N/2)):
                P_element += C[mu, a] * C[nu, a].conj()
            P[mu, nu] = P_element*2
    return P


def G_element(mu: int, nu: int, P, TEI) -> float:
    g_element = 0
    for lamda in range(2):
        for sigma in range(2):
            g_element += P[lamda, sigma] * \
                (TEI[mu-1, nu-1, sigma, lamda] -
                 0.5 * TEI[mu-1, lamda, sigma, nu-1])
    return g_element


def P2G(P, TEI):
    n = len(P[0])
    G = np.zeros((n, n))
    for mu in range(2):
        for nu in range(2):
            G[mu, nu] = G_element(mu+1, nu+1, P, TEI)
    return G


def solve_equ(F_t):
    epsilon, C_t = la.eig(F_t)
    epsilon = np.diag(epsilon)
    return epsilon, C_t

# =========================================================


def scf(Basis_Set, Nuclear_Coordinates):
    print("{:=^50}".format(" SCF with STO-3G "))
    scf_matrix = SCF_Matrix(Basis_Set, Nuclear_Coordinates)
    S = scf_matrix.cal_S()
    H_core = scf_matrix.cal_T() + scf_matrix.cal_V()
    TEI = scf_matrix.cal_tei()
    # del scf_matrix
    print('S = \n', S)
    print('H^core = \n', H_core)
    print('TEI = \n', TEI)
    X = S2X(S)
    G = np.zeros((2, 2))
    n = 0
    Delta_E = np.ones((2, 2))
    epsilon_old = np.zeros((2, 2))
    while (np.max(np.abs(Delta_E)) > 1e-6):
        n += 1
        print('INTERATION %0.f : \n'%(n))
        F = H_core + G
        F_t = X.conj().T @ F @ X
        epsilon, C_t = solve_equ(F_t)
        print('E = \n', epsilon, '\n')
        Delta_E = epsilon - epsilon_old
        epsilon_old = epsilon
        C = X @ C_t
        print('C = \n', C, '\n')
        P = C2P(C)
        print('P = \n', P, '\n')
        print("{:*^50}".format(""))
        G = P2G(P, TEI)
    print("{:=^50}".format(" CALCULATION CONVERGED "))
    return epsilon

# =========================================================


H_sto_3g = np.array([
    [0.444635, 0.168856],
    [0.535328, 0.623913],
    [0.154329, 3.42525]
])

R = np.array([
    [0, 0, 0],
    [0, 0, 1.4]
])


print('E = \n',scf(H_sto_3g, R))
