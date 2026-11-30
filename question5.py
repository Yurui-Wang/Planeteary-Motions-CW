import numpy as np
import matplotlib.pyplot as plt

GM = 1.327e20

trajectories =[{'a' : 96609488185.98654, 'e' : 0.5485021482776044, 'label' : 'v0=20000'},
               {'a' : 176865899403.41522, 'e' : 0.15416142679502154, 'label' : 'v0=32000'},
               {'a' : 214611913563.29315, 'e' : 0.3029277940999296, 'label' : 'v0=34000'}]

theta = np.linspace(0, 2 * np.pi, 200)

plt.figure()

for traj in trajectories:
    a, e = traj['a'], traj['e']
    r = (a * (1 - e**2)) / (1 + e * np.cos(theta))
    h = np.sqrt(GM * a * (1 - e**2))

    dtheta_dt = h / (r**2)
    dAdt = 0.5 * (r**2) * dtheta_dt

    plt.plot(theta, dAdt, label=f"{traj['label']}")

plt.xlabel('Angle (Radians)')
plt.ylabel('Areal Velocity (dA/dt)')
plt.title('Keplers Second Law : Constant Areal Velocity')
plt.legend()
plt.grid(True)
plt.show
