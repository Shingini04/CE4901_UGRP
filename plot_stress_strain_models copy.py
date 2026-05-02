import numpy as np
import matplotlib.pyplot as plt

strain = -np.loadtxt("strain.out")

msm = -np.loadtxt("msm.out")
sm = -np.loadtxt("sm.out")
mander = -np.loadtxt("mander.out")
pop = -np.loadtxt("popovics.out")

# recorder outputs have two columns → take force column
msm = msm[:,1]
sm = sm[:,1]
mander = mander[:,1]
pop = pop[:,1]

plt.figure(figsize=(8,6))

plt.plot(strain, msm, color="blue", linewidth=2,
         label="mSM model (FRP + steel)")

plt.plot(strain, sm, "--", color="red", linewidth=2,
         label="SM model (FRP)")

plt.plot(strain, mander, "--", color="black", linewidth=2,
         label="Mander (steel)")

plt.plot(strain, pop, ":", color="black", linewidth=2,
         label="Popovics-Saenz (unconfined)")

plt.xlabel("Strain ε [-]", fontsize=14)
plt.ylabel("Stress σ [MPa]", fontsize=14)

plt.xlim(0,0.05)
plt.ylim(0,125)

plt.grid(True)

plt.legend(loc="upper right")

plt.show()