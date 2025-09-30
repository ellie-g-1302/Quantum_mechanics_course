import numpy as np
import matplotlib .pyplot as plt
from scipy.linalg import expm
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm


## Problem 5 on homework 5 -----------------------------------------------------------------------------
## first thing we want to do here is define our vectors for the four scenarios. Reminder, we want to 
## find the probability of a sigma_z measuring giving us a qubit A yielding +1, qubit B yielding +1, 
## qubit A yielding +1 AND qubit B yielding -1, and qubit A yielding +1 AND qubit B yielding +1

## Iniatilizing The matrix to find our probability
A1 = np.array([[1],[0]])
B1 = np.array([[1],[0]])
Bneg1 = np.array([[0],[1]])

## Getting the outer product and tensor product
PA0 = np.array([[1, 0, 0, 0], 
                 [0, 1, 0, 0],
                 [0, 0, 0, 0],
                 [0, 0, 0, 0]])
PB0 = np.array([[1, 0, 0, 0], 
                 [0, 0, 0, 0],
                 [0, 0, 1, 0],
                 [0, 0, 0, 0]])
P01 = np.array([[0, 0, 0, 0], 
                 [0, 1, 0, 0],
                 [0, 0, 0, 0],
                 [0, 0, 0, 0]])
P00 = np.array([[1, 0, 0, 0], 
                 [0, 0, 0, 0],
                 [0, 0, 0, 0],
                 [0, 0, 0, 0]])

## Initialzing Data
psi_init =np. array ([[0] ,[1], [0], [0]])
psi_init = psi_init /np.linalg.norm(psi_init)
PA0_array = np.array([])
PB0_array = np.array([])
P01_array = np.array([])
P00_array = np.array([])

## Now We define constants and 
dt =0.1
hbar =1/(2* np.pi)
t_array =np. linspace (1 , 2048, 2048) *dt
psi = psi_init
J = 2
Sx = (hbar) / 2 * np.array([[0, 1],
              [1, 0]])
Sy = (hbar) / 2 * np.array([[0, -1j],
              [1j, 0]])
Sz = (hbar) / 2 * np.array([[1, 0],
              [0, -1]])


for t in t_array:
    H  = (J / hbar) * (np.tensordot(Sx, Sx, axes = 0) + 
                     np.tensordot(Sy, Sy, axes = 0) + 
                     np.tensordot(Sz, Sz, axes = 0))
    H_new = np.reshape(H, (4,4))
    U = expm(-1j * H_new * dt / hbar)
    psi = U@psi
    

    PA0_array = np.append(PA0_array, np.real((psi.conj().T)@ PA0 @ psi))
    PB0_array = np.append(PB0_array, np.real((psi.conj().T)@ PB0 @ psi))
    P01_array = np.append(P01_array, np.real((psi.conj().T)@ P01 @ psi))
    P00_array = np.append(P00_array, np.real((psi.conj().T)@ P00 @ psi))

    
plt.plot(t_array, PA0_array, label="Part A) PA0")
plt.plot(t_array, PB0_array, label ="Part B) PB0")
plt.plot(t_array, P01_array, label = "Part C) P01")
plt.plot(t_array, P00_array, label = "Part D) P00")
plt.legend()
plt.xscale("log")
plt.xlabel("time (s)")
plt.ylabel("Probability")
plt.savefig("/Users/admin/Desktop/immmm.png", dpi=800)