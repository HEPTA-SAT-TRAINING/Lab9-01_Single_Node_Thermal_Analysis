import numpy as np
import matplotlib.pyplot as plt


def f1(x, t, s_f):
    # Heat input
    if s_f == 0:
        Qt = 0       # Eclipse
    elif s_f == 1:
        Qt = 20      # Sunlight

    # Thermal parameters
    epsi = 0.888
    sig = 5.669e-8
    A = 0.06         # m^2
    Fu = 0.8
    m = 1.0          # kg
    c = 905          # J/(kg K)
    Qi = 0            # W, internal heat generation

    # Thermal balance equation
    f = (Qt + Qi - epsi * sig * A * Fu * x**4) / (m * c)

    return f


# Initial value
x0 = 273.15
t0 = 0.0

# Time and interval
T = 20000
n = 20000
dt = T / n

# Sunlight / eclipse
s_f = 0
s_t = 0
sunny_time = 60 * 60
shade_time = 30 * 60

# Temperature and time arrays
x = np.zeros(n + 1)
t = np.zeros(n + 1)
x[0] = x0
t[0] = t0


# Runge-Kutta method
for i in range(n):

    # Sunlight / eclipse flag
    if s_t > shade_time:
        s_f = 1
        if s_t > sunny_time + shade_time:
            s_f = 0
            s_t = 0
    else:
        s_f = 0

    s_t = s_t + dt

    # Fourth-order Runge-Kutta
    k_1 = dt * f1(x[i], t[i], s_f)
    k_2 = dt * f1(x[i] + k_1 / 2, t[i] + dt / 2, s_f)
    k_3 = dt * f1(x[i] + k_2 / 2, t[i] + dt / 2, s_f)
    k_4 = dt * f1(x[i] + k_3, t[i] + dt, s_f)

    x[i + 1] = x[i] + 1 / 6 * (k_1 + 2 * k_2 + 2 * k_3 + k_4)
    t[i + 1] = t[i] + dt


# Plot
plt.plot(t, x, label="numerical")
plt.xlabel("time [s]")
plt.ylabel("T [K]")
plt.legend()
plt.show()
