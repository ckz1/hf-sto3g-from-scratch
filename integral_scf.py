import numpy as np
from numpy import linalg as la
from scipy.special import erf


def overlap_integral(alpha: float, R_A: list, beta: float, R_B: list) -> float:
    sum_exponents = alpha + beta
    product_exponents = alpha * beta
    quotient_exponents = product_exponents/sum_exponents
    # difference_centers = R_A - R_B
    difference_centers = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    OI = (np.pi/sum_exponents)**1.5 * \
        np.exp(-quotient_exponents*difference_centers**2)
    # 归一化系数
    OI = (4*alpha*beta/np.pi**2)**0.75 * OI
    return OI


def kinetic_energy_integral(alpha: float, R_A: list, beta: float, R_B: list) -> float:
    """
    cal `(A|1/2 nabla^2 |B)` 
    Para:
    alpha : expo of A 
    """
    sum_exponents = alpha + beta
    product_exponents = alpha * beta
    quotient_exponents = product_exponents/sum_exponents
    # difference_centers = R_A - R_B
    difference_centers = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    # KEI = product_exponents/sum_exponents*(3-2*sum_exponents/product_exponents*difference_centers**2)*(
    #     np.pi/sum_exponents)**1.5*np.exp(-product_exponents/sum_exponents*difference_centers**2)
    KEI = quotient_exponents*(3-2*quotient_exponents*difference_centers**2)*(
        np.pi/sum_exponents)**1.5*np.exp(-quotient_exponents*difference_centers**2)
    # 归一化
    KEI = (4*alpha*beta/np.pi**2)**0.75 * KEI
    return KEI


def nuclear_attraction_integral(alpha: float, R_A: list, beta: float, R_B: list, Z_C: int, R_C: list) -> float:
    def F0(t): return 0.5*(np.pi/t)**0.5*erf(t**0.5)
    sum_exponents = alpha + beta
    product_exponents = alpha * beta
    quotient_exponents = product_exponents/sum_exponents
    # difference_centers = R_A - R_B
    difference_centers_AB = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    R_P = (alpha*np.array(R_A, dtype=float)+beta *
           np.array(R_B, dtype=float))/(alpha+beta)
    # 当A=B时，有A=B=C，此时|R_P-R_C|=0,零出现在分母上会导致错误
    # difference_centers_PC = la.norm(
    #     np.array(R_P, dtype=float) - np.array(R_C, dtype=float))
    difference_centers_PC = la.norm(R_P - np.array(R_C, dtype=float))
    # 如果为0，调整为eps
    difference_centers_PC = np.maximum(
        difference_centers_PC, np.finfo(float).eps)
    NAI = -2*np.pi/sum_exponents*Z_C * \
        np.exp(-quotient_exponents*difference_centers_AB**2) * \
        F0(sum_exponents*difference_centers_PC**2)
    # 归一化
    NAI = (4*alpha*beta/np.pi**2)**0.75 * NAI
    return NAI

# 能否针对原初高斯函数定义一种数据类型，包含轨道系数和中心两个数据


def two_electron_integral(alpha: float, R_A: list, beta: float, R_B: list, gamma: float, R_C: list, delta: float, R_D: list) -> float:
    def F0(t): return 0.5*(np.pi/t)**0.5*erf(t**0.5)
    sum_exponents_AB = alpha + beta
    product_exponents_AB = alpha * beta
    sum_exponents_CD = gamma + delta
    product_exponents_CD = gamma * delta
    quotient_exponents_AB = product_exponents_AB/sum_exponents_AB
    quotient_exponents_CD = product_exponents_CD/sum_exponents_CD
    sum_all_exponents = sum_exponents_AB + sum_exponents_CD
    # difference_centers = R_A - R_B
    difference_centers_AB = la.norm(
        np.array(R_A, dtype=float) - np.array(R_B, dtype=float))
    difference_centers_CD = la.norm(
        np.array(R_C, dtype=float) - np.array(R_D, dtype=float))
    R_P = (alpha*np.array(R_A, dtype=float)+beta *
           np.array(R_B, dtype=float))/(alpha+beta)
    R_Q = (gamma*np.array(R_C, dtype=float)+delta *
           np.array(R_D, dtype=float))/(gamma+delta)
    # difference_centers_PQ = la.norm(
    #     np.array(R_P, dtype=float) - np.array(R_Q, dtype=float))
    difference_centers_PQ = la.norm(R_P - R_Q)
    # |R_P-R_Q|可能为0
    difference_centers_PQ = np.maximum(
        difference_centers_PQ, np.finfo(float).eps)
    TEI = 2*np.pi**2.5/(sum_exponents_AB*sum_exponents_CD*sum_all_exponents**0.5)*np.exp(-quotient_exponents_AB*difference_centers_AB ** 2
                                                                                         - quotient_exponents_CD*difference_centers_CD ** 2)*F0(sum_exponents_AB*sum_exponents_CD/sum_all_exponents*difference_centers_PQ**2)
    # 归一化
    TEI = (16*alpha*beta*gamma*delta/np.pi**4)**0.75 * TEI
    return TEI


# print(overlap_integral(1, [0, 0, 0], 1, [0, 0, 0]))

# class SCF_Matrix():
#     import numpy as np

#     def __init__(self, basis_set, nuclear_coordinates):
#         # the number of electrons is 2
#         self.basis_set = basis_set
#         self.R = nuclear_coordinates

#     def cal_S(self):
#         # 初始化
#         S = np.ones((2, 2))
#         # 循环求解S矩阵
#         for ind_row in range(2):
#             for ind_col in range(2):
#                 # 循环计算重叠矩阵元
#                 S_element = 0
#                 for n in range(3):
#                     for m in range(3):
#                         S_element += self.basis_set[n, 0]*self.basis_set[m, 0]*overlap_integral(
#                             self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col])
#                 S[ind_row, ind_col] = S_element
#         return S

#     def cal_T(self):
#         # 初始化
#         T = np.ones((2, 2))
#         # 循环求解矩阵
#         for ind_row in range(2):
#             for ind_col in range(2):
#                 # 循环计算重叠矩阵元
#                 T_element = 0
#                 for n in range(3):
#                     for m in range(3):
#                         T_element += self.basis_set[n, 0]*self.basis_set[m, 0]*kinetic_energy_integral(
#                             self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col])
#                 T[ind_row, ind_col] = T_element
#         return T

#     def cal_V(self):
#         # 初始化
#         V = np.ones((2, 2))
#         # 循环求解矩阵
#         for ind_row in range(2):
#             for ind_col in range(2):
#                 # 循环计算重叠矩阵元
#                 V_element = 0
#                 for n in range(3):
#                     for m in range(3):
#                         # 1. 核电荷数为1，2.需要计算每个原子核的产生的势能
#                         V_element += self.basis_set[n, 0]*self.basis_set[m, 0]*nuclear_attraction_integral(
#                             self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col], Z_C=1, R_C=self.R[0])
#                         V_element += self.basis_set[n, 0]*self.basis_set[m, 0]*nuclear_attraction_integral(
#                             self.basis_set[n, 1], self.R[ind_row], self.basis_set[m, 1], self.R[ind_col], Z_C=1, R_C=self.R[1])
#                 V[ind_row, ind_col] = V_element
#         return V

#     def cal_tei_element(self, mu: int, nu: int, lamda: int, sigma: int):
#         # 计算双电子积分
#         tei_element = 0
#         # 对GF进行遍历 - 3
#         for j in range(3):
#             for k in range(3):
#                 for m in range(3):
#                     for n in range(3):
#                         tei_element += H_sto_3g[j, 0]*H_sto_3g[k, 0]*H_sto_3g[m, 0]*H_sto_3g[n, 0]*two_electron_integral(
#                             H_sto_3g[j, 1], R[mu-1], H_sto_3g[k, 1], R[nu-1], H_sto_3g[m, 1], R[lamda-1], H_sto_3g[n, 1], R[sigma-1])
#         return tei_element

#     def cal_tei(self):
#         tei = np.zeros((2, 2, 2, 2))
#         d = tei.shape[0]
#         for j in range(d):
#             for k in range(d):
#                 for m in range(d):
#                     for n in range(d):
#                         #
#                         tei[j, k, m, n] = self.cal_tei_element(
#                             j+1, k+1, m+1, n+1)
#         return tei


# ============================================================================

def cal_tei_element(mu: int, nu: int, lamda: int, sigma: int, basis_set, R) -> float:
    tei_element = 0
    for j in range(3):
        for k in range(3):
            for m in range(3):
                for n in range(3):
                    tei_element += basis_set[j, 0]*basis_set[k, 0]*basis_set[m, 0]*basis_set[n, 0]*two_electron_integral(
                        basis_set[j, 1], R[mu-1], basis_set[k, 1], R[nu-1], basis_set[m, 1], R[lamda-1], basis_set[n, 1], R[sigma-1])
    return tei_element

def cal_S_H_core_TEI(basis_set, R):
    S = np.ones((2, 2))
    for ind_row in range(2):
        for ind_col in range(2):
            S_element = 0
            for n in range(3):
                for m in range(3):
                    S_element += basis_set[n, 0]*basis_set[m, 0]*overlap_integral(
                            basis_set[n, 1], R[ind_row], basis_set[m, 1], R[ind_col])
            S[ind_row, ind_col] = S_element
    T = np.ones((2, 2))
    # 循环求解矩阵
    for ind_row in range(2):
        for ind_col in range(2):
            # 循环计算重叠矩阵元
            T_element = 0
            for n in range(3):
                for m in range(3):
                    T_element += basis_set[n, 0]*basis_set[m, 0]*kinetic_energy_integral(
                        basis_set[n, 1], R[ind_row], basis_set[m, 1], R[ind_col])
            T[ind_row, ind_col] = T_element

    V = np.ones((2, 2))
    for ind_row in range(2):
        for ind_col in range(2):
            V_element = 0
            for n in range(3):
                for m in range(3):
                    V_element += basis_set[n, 0]*basis_set[m, 0]*nuclear_attraction_integral(
                        basis_set[n, 1], R[ind_row], basis_set[m, 1], R[ind_col], Z_C=1, R_C=R[0])
                    V_element += basis_set[n, 0]*basis_set[m, 0]*nuclear_attraction_integral(
                        basis_set[n, 1], R[ind_row], basis_set[m, 1], R[ind_col], Z_C=1, R_C=R[1])
            V[ind_row, ind_col] = V_element
    H_core = T + V

    tei = np.zeros((2, 2, 2, 2))
    d = tei.shape[0]
    for j in range(d):
        for k in range(d):
            for m in range(d):
                for n in range(d):
                    tei[j, k, m, n] = cal_tei_element(
                        j+1, k+1, m+1, n+1, basis_set, R)
                    
    return S,H_core,tei




# H_sto_3g = np.array([
#     [0.444635, 0.168856],
#     [0.535328, 0.623913],
#     [0.154329, 3.42525]
# ])

# R = np.array([
#     [0, 0, 0],
#     [0, 0, 1.4]
# ])
#
# scf_matrix = SCF_Matrix(H_sto_3g, R)
# print('S = \n', scf_matrix.cal_S())
# print('T = \n', scf_matrix.cal_T())
# print('V = \n', scf_matrix.cal_V())
# print('H^core = \n', scf_matrix.cal_T()+scf_matrix.cal_V())
# print('TEI = \n', scf_matrix.cal_tei())


def S2X(S):
    # 正则正交化
    # 可优化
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
            # 系数2是如何得到的
            P_element = 0
            for a in range(int(N/2)):
                P_element += C[mu, a] * C[nu, a].conj()
            P[mu, nu] = P_element*2
    return P


def G_element(mu, nu, P, TEI):
    g_element = 0
    # 对指标lambda,sigma进行循环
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
            # print(lamda + sigma, '\n', G_element(lamda, sigma))
            G[mu, nu] = G_element(mu+1, nu+1, P, TEI)
    return G

# 变换后的F_t没有用上，即重复了
# def solve_equ(F, X):
#     F_t = X.conj().T @ F @ X
#     epsilon, C_t = la.eig(F_t)
#     epsilon = np.diag(epsilon)
#     return epsilon, C_t


def solve_equ(F_t):
    epsilon, C_t = la.eig(F_t)
    epsilon = np.diag(epsilon)
    return epsilon, C_t

# ===============================================================


# def scf(Basis_Set, Nuclear_Coordinates):
#     # 1
#     scf_matrix = SCF_Matrix(Basis_Set, Nuclear_Coordinates)
#     S = scf_matrix.cal_S()
#     H_core = scf_matrix.cal_T() + scf_matrix.cal_V()
#     TEI = scf_matrix.cal_tei()
#     del scf_matrix
#     # 2.
#     X = S2X(S)
#     G = np.zeros((2, 2))
#     n = 0
#     Delta_E = np.ones((2, 2))
#     epsilon_old = np.zeros((2, 2))
#     while (np.max(np.abs(Delta_E)) > 1e-6):
#         n += 1
#         F = H_core + G
#         F_t = X.conj().T @ F @ X
#         epsilon, C_t = solve_equ(F, X)
#         Delta_E = epsilon - epsilon_old
#         epsilon_old = epsilon
#         C = X @ C_t
#         P = C2P(C)
#         G = P2G(P, TEI)
#     return epsilon

# def scf(S, H_core,TEI):
#     X = S2X(S)
#     G = np.zeros((2, 2))
#     n = 0
#     Delta_E = np.ones((2, 2))
#     epsilon_old = np.zeros((2, 2))
#     while (np.max(np.abs(Delta_E)) > 1e-6):
#         n += 1
#         F = H_core + G
#         F_t = X.conj().T @ F @ X
#         epsilon, C_t = solve_equ(F, X)
#         Delta_E = epsilon - epsilon_old
#         epsilon_old = epsilon
#         C = X @ C_t
#         P = C2P(C)
#         G = P2G(P, TEI)
#     return epsilon


def scf(Basis_Set, Nuclear_Coordinates):
    S,H_core,TEI = cal_S_H_core_TEI(Basis_Set,Nuclear_Coordinates)
    X = S2X(S)
    G = np.zeros((2, 2))
    n = 0
    Delta_E = np.ones((2, 2))
    epsilon_old = np.zeros((2, 2))
    while (np.max(np.abs(Delta_E)) > 1e-6):
        n += 1
        F = H_core + G
        F_t = X.conj().T @ F @ X
        epsilon, C_t = solve_equ(F_t)
        Delta_E = epsilon - epsilon_old
        epsilon_old = epsilon
        C = X @ C_t
        P = C2P(C)
        G = P2G(P, TEI)
    return epsilon


H_sto_3g = np.array([
    [0.444635, 0.168856],
    [0.535328, 0.623913],
    [0.154329, 3.42525]
])

R = np.array([
    [0, 0, 0],
    [0, 0, 1.8]
])



if __name__ == "__main__":
    print(scf(H_sto_3g, R))
    print(scf(H_sto_3g, np.array([[0, 0, 0], [0, 0, 2.0]])))




# scf_matrix = SCF_Matrix(H_sto_3g, R)
# S,H_core,TEI = scf_matrix.cal_S(), scf_matrix.cal_T() + scf_matrix.cal_V(), scf_matrix.cal_tei()
# print(scf(S,H_core,TEI))

# # print(scf(H_sto_3g, np.array([[0,0,0],[0,0,1.8]])))
# R = np.array([
#     [0, 0, 0],
#     [0, 0, 1.8]
# ])
# # scf_matrix = SCF_Matrix(H_sto_3g, np.array([[0,0,0],[0,0,1.8]]))
# S,H_core,TEI = scf_matrix.cal_S(), scf_matrix.cal_T() + scf_matrix.cal_V(), scf_matrix.cal_tei()
# print(scf(S,H_core,TEI))
