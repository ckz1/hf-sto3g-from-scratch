from integral_scf import scf
import numpy as np

H_sto_3g = np.array([
    [0.444635, 0.168856],
    [0.535328, 0.623913],
    [0.154329, 3.42525]
])

R = np.array([
    [0, 0, 0],
    [0, 0, 2.0]
])

print(scf(H_sto_3g, R))

print(scf(H_sto_3g, np.array([[0,0,0],[0,0,1.4]])))


