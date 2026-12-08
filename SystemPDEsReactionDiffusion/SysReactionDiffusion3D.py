#ref matlab: https://www.mathworks.com/help/matlab/math/solve-system-of-pdes.html
#System of PDEs in 1D(disp on 3D graph)
# PDE equ-1: ∂u1/∂t = 0.024 (∂^2 u1/ ∂x^2) − F(u1−u2)
# PDE equ-2: ∂u2/∂t = 0.170 (∂^2 u1/ ∂x^2) + F(u1−u2)
# Y = F(y) = exp(5.73*y) - exp(-11.46*y)
# IC u1(x,0)=1 ; u2(x,0)=0
#BC ∂/∂x(u1(0,t)=0 ; u2(0,t)=0 ; ∂/∂x u2(1,t)=0 ; u1(1,t)=1  --> Neumann BC at derivative, Dirichlet not
#Display as graph 3D

import numpy as np
import matplotlib.pyplot as plt

D1 = 0.024
D2 = 0.170

# Spatial and time parameters
N = 200
L = 1.0
dx = L / N
dt = 0.00005 #stability condition: ((2Dmax dt)/dx^2) <= 1/2
T = 2
nt = int(T / dt)

U1 = np.zeros((N+1, nt+1))
U2 = np.zeros((N+1, nt+1))
UU1 = np.zeros((51, 51))

x = np.linspace(0, L, N + 1)
t = np.linspace(0, T, nt + 1)

r1 = D1 * dt / dx**2
r2 = D2 * dt / dx**2

# Initial conditions
U1[:, 0] = 1.0
U2[:, 0] = 0.0

# Time integration
for n in range(nt): #numbers of time steps
    u1 = U1[:, n]
    u2 = U2[:, n]

    u1_new = u1.copy()
    u2_new = u2.copy()

    # Reaction term
    y = u1 - u2
    F = np.exp(5.73*y) - np.exp(-11.46*y)

    # Equation 1: u1
    u1_new[1:N] = (
        u1[1:N]
        + r1*(u1[2:N+1] - 2*u1[1:N] + u1[0:N-1])
        - dt*F[1:N]
    )

    # Neumann at x=0
    u1_new[0] = (
        u1[0] + 2*r1*(u1[1]-u1[0]) - dt*F[0]
    )

    # Dirichlet at x=1
    u1_new[N] = 1.0

    # Equation 2: u2
    u2_new[1:N] = (
        u2[1:N]
        + r2*(u2[2:N+1] - 2*u2[1:N] + u2[0:N-1])
        + dt*F[1:N]
    )

    # Dirichlet at x=0
    u2_new[0] = 0.0

    # Neumann at x=1
    u2_new[N] = (
        u2[N] + 2*r2*(u2[N-1]-u2[N]) + dt*F[N]
    )

    # Save next time level
    U1[:, n+1] = u1_new
    U2[:, n+1] = u2_new

print('Result:')
print('U1:\n',U1,'\n')
print('U2:\n',U2)

# 3D surface U1
# Select 51 nodes only in each direction
ix = np.arange(0, N+1, 4)       # x: 0 to 1
it = np.arange(0, nt+1, 800)   # t: 0 to 2

# Save selected solution values
np.savetxt(
    "U1.txt",
    U1[np.ix_(ix, it)],
    fmt="%.6f",
    header="U1[x,t] = U1[row,column] (rows=x, columns=t)",
    comments=""
)
np.savetxt("x.txt", x[ix], fmt="%.6f")
np.savetxt("t.txt", t[it], fmt="%.6f")


#print(U1[196,40000]) as last value before U1[200,40000]=1 on U1.txt
#but on console last value before last position[200,40000]=1 is U1[199,40000]
#try to print other value as you liked use print(U1[index_x,index_t])

# Select 51 nodes in each direction
ix = np.arange(0, N+1, 4)       # x: 0 to 1
it = np.arange(0, nt+1, 800)    # t: 0 to 2

X, TT = np.meshgrid(
    x[ix],
    t[it],
    indexing='ij'
)

# Extract values: rows=x, columns=time
Z = U1[np.ix_(ix, it)]

fig = plt.figure(figsize=(11, 7))
ax = fig.add_subplot(111, projection='3d')

#change to x axis & t-axis intersect in 0,0
ax.set_xlim(0, 1)
ax.set_ylim(0, 2)
# View from the x=0, t=0 corner
ax.view_init(elev=30, azim=-135)

surf = ax.plot_surface(
        X, TT, Z,
        cmap='viridis',
        edgecolor='none'
)

ax.set_xlabel('Distance x')
ax.set_ylabel('Time t')
ax.set_zlabel('u1(x,t)')
ax.set_title('System PDEs of Reaction-Diffusion')

fig.colorbar(surf, ax=ax, shrink=0.6, label='u1')

plt.tight_layout()

## 3D surface U2
Z2 = U2[np.ix_(ix, it)]

fig2 = plt.figure(figsize=(11, 7))
ax = fig2.add_subplot(111, projection='3d')

ax.set_xlim(0, 1)
ax.set_ylim(0, 2)
# View from the x=0, t=0 corner
ax.view_init(elev=30, azim=-135)

surf = ax.plot_surface(
        X, TT, Z2,
        cmap='viridis',
        edgecolor='none'
)

ax.set_xlabel('Distance x')
ax.set_ylabel('Time t')
ax.set_zlabel('u2(x,t)')
ax.set_title('System PDEs of Reaction-Diffusion')

fig2.colorbar(surf, ax=ax, shrink=0.6, label='u2')

plt.tight_layout()
plt.show()

