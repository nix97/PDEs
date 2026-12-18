# Solution of Maxwell equations as Electromagnetic wave(Electrical field-Magnetic field)
# To determine Ez(x,y,t) as Electrical field, Bx(x,y,t) as Magnetic field to y-direction, By(x,y,t) to x-direction
# t on function Ez(x,y,t), etc count at Final time(total time), where total time = nt . dt, so we can set nt on time loop to desire total time
# Using Yee Grid, FDTD(Finite Difference Time Domain)
# TMz Transverse of Magnetic to z-direction (Ez) on 2D (x,y)


import numpy as np
import matplotlib.pyplot as plt

# Physical constants
eps = 8.854187817e-12 #Electrical vacuum permitivity (Farad/m)
mu = 4*np.pi*1e-7 #magnetic vacuum permeability H/m (H is Henry) or N/A^2
c = 1/np.sqrt(mu*eps) #speed of light in a vacuum m/s

# Grid
nx, ny = 100, 100 #dimension of grid 100 x 100
dx = dy = 1e-3 #in m
Mx = nx * dx #right boundary of x (0.1 m)
My = ny * dy #right boundary of y (0.1 m)

# CFL condition
dt = 0.99/(c*np.sqrt(1/dx**2 + 1/dy**2)) #time step size
nt = 500 #numbers of time steps
Mt =nt * dt #total time

# Fields
Ez = np.zeros((nx, ny)) #Electric field (V/m); where E=c.B
Ez_history = np.zeros((nx, ny))

Hx = np.zeros((nx, ny-1)) #Magnetic field intensity (A/m)
Hy = np.zeros((nx-1, ny))
Bx = np.zeros((nx, ny-1)) #Magnetic field (Tesla or N/A.m); where B=mu.H
By = np.zeros((nx-1, ny))

# Source location
ix, iy = nx//2, ny//2

# Gaussian pulse
t0 = 30
spread = 10

for n in range(nt):
    # Update magnetic field
    Hx -= (dt/(mu*dy))*(Ez[:,1:] - Ez[:,:-1]) #H is magnetic field intensity (Ampere/m)

    Hy += (dt/(mu*dx))*(Ez[1:,:] - Ez[:-1,:])

    Bx[0:, 0:] = mu * Hx #Bx is magnetic field (Tesla or T)
    By[0:, 0:] = mu * Hy

    # Update electric field
    curlH = (
        (Hy[1:,1:-1] - Hy[:-1,1:-1])/dx
        -
        (Hx[1:-1,1:] - Hx[1:-1,:-1])/dy
    )

    Ez[1:-1,1:-1] += (dt/eps)*curlH

     # Gaussian source
    pulse = np.exp(-((n-t0)/spread)**2)
    Ez[ix,iy] += pulse  #Volt/m as Electric field

print("Ez (Electric field to z-direction) :")
print(Ez,"\n")
print("Bx (Magnetic field to y-direction) :")
print(Bx,"\n")
print("By (Magnetic field to x-direction) :")
print(By)

# Save Ez into txt file
np.savetxt(
    "Ez.txt",
    Ez,
    fmt="%14.6e",
    header=" Ez[x,y] = Ez[row,column] (rows=x, columns=y)",
    comments="Electrical Field at z-direction (Ez) at Position x, y at Final time;"
)

# Save Bx into txt file
np.savetxt(
    "Bx.txt",
    Bx,
    fmt="%14.6e",
    header=" Bx[x,y] = Bx[row,column] (rows=x, columns=y)",
    comments="Magnetic Field at y-direction (Bx) at Position x, y at Final time;"
)

# Save By into txt file
np.savetxt(
    "By.txt",
    By,
    fmt="%14.6e",
    header=" By[x,y] = By[row,column] (rows=x, columns=y)",
    comments="Magnetic Field at x-direction (By) at Position x, y at Final time;"
)

# Visualization 2D Ez(x,y) at Final time
plt.ion()

fig, ax = plt.subplots()
im = ax.imshow(Ez.T, origin="lower",
               cmap="RdBu", vmin=-1, vmax=1)

fig.colorbar(im, ax=ax, label="Ez")
ax.set_title("Electromagnetic Wave - Electric Field(Ez)")
ax.set_xlabel("Position x ( 1e-3 m )")
ax.set_ylabel("Position y ( 1e-3 m )")
plt.show(block=False)

im = ax.imshow(
    Ez.T,
    origin="lower",
    cmap="RdBu",
    vmin=-0.02,
    vmax=0.02,
    interpolation="nearest"
)

# Inside the for loop
if n % 5 == 0:
    im.set_data(Ez.T)
    im.set_clim(-0.02, 0.02)

    ax.set_title(f"FDTD: Ez, step = {n}")
    fig.canvas.draw_idle()
    fig.canvas.flush_events()
    plt.pause(0.001)

# After the for loop
plt.ioff()

# Visualization 3D Ez at Final time
fig2 = plt.figure(figsize=(11, 7))
ax = fig2.add_subplot(111, projection='3d')

# View from the x=0, t=0 corner
ax.view_init(elev=30, azim=-135)

X2,Y2 = np.meshgrid(np.linspace(0,Mx,nx),np.linspace(0,My ,ny), indexing='ij')
Z2 = Ez
surf = ax.plot_surface(
        X2, Y2, Z2,
        cmap="RdBu",
        edgecolor='none'
)
ax.set_xlabel('Position x ( m )')
ax.set_ylabel('Position y ( m )')
ax.set_zlabel('Ez(x,y)')
ax.set_title('Electromagnetic Wave - Electric Field to z-direction (Ez)')


# Visualization 3D Bx
fig3 = plt.figure(figsize=(11, 7))
ax = fig3.add_subplot(111, projection='3d')

ax.view_init(elev=30, azim=-135)

x_Bx = np.arange(nx) * dx
y_Bx = (np.arange(ny-1) + 0.5) * dy

Y3, X3 = np.meshgrid(y_Bx, x_Bx)
Z3 = Bx

ax.plot_surface(X3, Y3, Z3, cmap='RdBu')
ax.set_xlabel('Position x ( m )')
ax.set_ylabel('Position y ( m )')
ax.set_zlabel('Bx(x,y)')
ax.set_title('Electromagnetic Wave - Magnetic Field to y-direction (Bx)')


# Visualization 3D By
fig4 = plt.figure(figsize=(11, 7))
ax = fig4.add_subplot(111, projection='3d')

#change to x axis & y-axis intersect in 0,0
ax.set_xlim(Mx, 0)
ax.set_ylim(0, My)

x_By = (np.arange(nx-1) + 0.5) * dx
y_By = np.arange(ny) * dy

X4, Y4 = np.meshgrid(x_By, y_By,  indexing='ij')
Z4 = By
ax.plot_surface(X4, Y4, Z4, cmap='RdBu')

ax.set_xlabel("Position x (m)")
ax.set_ylabel("Position y (m)")
ax.set_zlabel('By(x,y)')
ax.set_title('Electromagnetic Wave - Magnetic Field to x-direction (By)')

plt.show()


"""
just notes:

#Plot Ez and cBx along one line

# Fixed x position, varying y
y_E = np.arange(ny) * dy
y_B = (np.arange(ny-1) + 0.5) * dy

fig, ax = plt.subplots()

ax.plot(y_E, Ez[ix, :], 'r-', label='Ez')
ax.plot(y_B, c * Bx[ix, :], 'b--', label='cBx')

ax.set_xlabel("Position y (m)")
ax.set_ylabel("Equivalent field (V/m)")
ax.set_title("Ez and cBx at fixed x")
ax.legend()
ax.grid()


fig4 = plt.figure(figsize=(11, 7))
ax = fig4.add_subplot(111, projection='3d')
# View from the x=0, t=0 corner
ax.view_init(elev=30, azim=-135)
#Z4=By[0:,:+1]
#print("By S",np.shape(By))
#By: (99, 100)
Z4 = By[:99, :100]
Z4 = np.pad(Z4, ((0, 1), (0, 0)), mode='edge')

#Z4 = np.pad(By, ((0, 0), (0, 1)), mode='edge')


print("By:", By.shape)
print("Z4:", Z4.shape)
print(X.shape, T.shape, Z4.shape)

surf = ax.plot_surface(
        X, T, Z4,
        cmap="RdBu",
        edgecolor='none'
)

ax.set_xlabel('Position x( m )')
ax.set_ylabel('Time t ( 1e-11 s )')
ax.set_zlabel('By(x,t)')
ax.set_title('Electromagnetic Wave - Magnetic Field to x-direction in 3D')



# Fixed x position, varying y
y_E = np.arange(ny) * dy
y_B = (np.arange(ny-1) + 0.5) * dy

fig, ax = plt.subplots()

ax.plot(y_E, Ez[ix, :], 'r-', label='Ez')
ax.plot(y_B, c * Bx[ix, :], 'b--', label='cBx')

ax.set_xlabel("Position y (m)")
ax.set_ylabel("Equivalent field (V/m)")
ax.set_title("Ez and cBx at fixed x")
ax.legend()
ax.grid()

plt.show()



Notes:

#Check magnitude if like
print("Max Ez:", np.max(Ez))
print("Min Ez:", np.min(Ez))
print("Max Bx:", np.max(Bx))
print("Min Bx:", np.min(Bx))
print("Max By:", np.max(By))
print("Min By:", np.min(By))

print("max(Bx.c)=", np.max(Bx*c))
print("max(By.c)=", np.max(By*c))


# Visualization 3D Ez,Bx,By
fig4 = plt.figure(figsize=(11, 7))
ax = fig4.add_subplot(111, projection='3d')
# View from the x=0, t=0 corner
ax.view_init(elev=30, azim=-135)

#Bx,By = np.meshgrid()
Z5=Ez
surf = ax.plot_surface(
        X, T, Z5,
        cmap="RdBu",               #cmap='viridis',
        edgecolor='none'
)

ax.set_xlabel('Position y')
ax.set_ylabel('Time t')
ax.set_zlabel('By(x,t)')
ax.set_title('Electromagnetic Wave - Magnetic Field to y-direction in 3D')

# Visualization 2D
plt.ion()

fig6, ax = plt.subplots()
im = ax.imshow(Ez_history.T, origin="lower",
               cmap="RdBu", vmin=-1, vmax=1)

fig6.colorbar(im, ax=ax, label="Ez")
ax.set_title("Electromagnetic Wave - Electric Field in 2D ")
ax.set_xlabel("Position x(m)")
ax.set_ylabel("Time t(s)")


#Perpendicular(Orthogonal)

fig, ax = plt.subplots()

# E field (vertical)
ax.arrow(0, 0, 0, 1, color='red',
         width=0.02, length_includes_head=True)
ax.text(0.1, 1, 'E (Ez)', color='red', fontsize=14)

# B field (horizontal)
ax.arrow(0, 0, 1, 0, color='blue',
         width=0.02, length_includes_head=True)
ax.text(1, 0.1, 'B', color='blue', fontsize=14)

ax.set_xlim(-0.5, 1.5)
ax.set_ylim(-0.5, 1.5)
ax.set_xlabel('B direction')
ax.set_ylabel('E direction')
ax.set_aspect('equal')
ax.grid(True)

plt.show()

plt.show(block=True)


"""

