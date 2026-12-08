#ref matlab: https://www.mathworks.com/help/matlab/math/solve-system-of-pdes.html
#System of PDEs in 1D(disp on 3D graph)
# PDE equ-1: ∂u1/∂t = 0.024 (∂^2 u1/ ∂x^2) − F(u1−u2)
# PDE equ-2: ∂u2/∂t = 0.170 (∂^2 u1/ ∂x^2) + F(u1−u2)
# Y = F(y) = exp(5.73*y) - exp(-11.46*y)
# IC u1(x,0)=1 ; u2(x,0)=0
#BC ∂/∂x(u1(0,t)=0 ; u2(0,t)=0 ; ∂/∂x u2(1,t)=0 ; u1(1,t)=1  --> Neumann BC at derivative, Dirichlet not

import numpy as np
import matplotlib.pyplot as plt

D1 = 0.024
D2 = 0.170
# Spatial and time parameters
N = 200
L = 1.0
dx = L / N
dt = 0.00005 #stability condition: ((Dmax dt)/dx^2) <= 1/2

#T = 0.1
T = 2
nt = int(T / dt)

x = np.linspace(0, L, N + 1)

r1 = D1 * dt / dx**2
r2 = D2 * dt / dx**2

# Initial conditions
u1 = np.ones(N + 1) #or u1(x,0)=1
u2 = np.zeros(N + 1) #or u2(x,0)=0

# Time integration

for n in range(nt):

    u1_new = u1.copy()
    u2_new = u2.copy()

    # Reaction term at current time level
    y = u1 - u2

    F = np.exp(5.73*y) - np.exp(-11.46*y)

    # --------------------------------
    # Equation 1: u1
    # --------------------------------

    # Interior nodes
    u1_new[1:N] = (
        u1[1:N]
        + r1*(u1[2:N+1] - 2*u1[1:N] + u1[0:N-1])  ##central diff 2nd-order
        - dt*F[1:N]
    )

    # Neumann boundary ∂u1/∂x  at x = 0 (bc at derivative)
    u1_new[0] = (
        u1[0]
        + 2*r1*(u1[1] - u1[0])  #central diff first-order
        - dt*F[0]
    )

    # Dirichlet boundary at x = 1 (bc at func)
    u1_new[N] = 1.0

    # --------------------------------
    # Equation 2: u2
    # --------------------------------

    # Interior nodes
    u2_new[1:N] = (
        u2[1:N]
        + r2*(u2[2:N+1] - 2*u2[1:N] + u2[0:N-1]) #central diff 2nd-order
        + dt*F[1:N]
    )

    # Dirichlet boundary at x = 0
    u2_new[0] = 0.0

    # Neumann boundary at x = 1
    u2_new[N] = (
        u2[N]
        + 2*r2*(u2[N-1] - u2[N])
        + dt*F[N]
    )

    # Update time level
    u1 = u1_new
    u2 = u2_new

print(u1)

plt.plot(x, u1, label='u1')
plt.plot(x, u2, label='u2')

plt.xlabel('x')
plt.ylabel('u')
plt.title('System of Reaction-Diffusion PDEs')
plt.legend()
plt.grid()
plt.show()


"""
notes:
print("u1 at x=0.99 :", u1[np.argmin(abs(x-0.99))])
print("u1 at x=0.995:", u1[np.argmin(abs(x-0.995))])
print("u1 at x=1.0  :", u1[-1])
print("u1 =", u1[199])

"""
