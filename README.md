# PDEs

![License](https://img.shields.io/github/license/nix97/pdes)
![Issues](https://img.shields.io/github/issues/nix97/pdes)
![Stars](https://img.shields.io/github/stars/nix97/pdes)
![PDEs](https://img.shields.io/badge/PDEs-Explicit%20FDM-green)
![Language](https://img.shields.io/badge/Language-C%23-239120?logo=c-sharp&logoColor=white)
![language](https://img.shields.io/badge/language-Python-blue.svg)
![language](https://img.shields.io/badge/language-Matlab-orange.svg)
![GitHub release downloads](https://img.shields.io/github/downloads/nix97/PDEs/latest/total)

## 1. PDEs Solver(Partial Differential Equations Solver)
### The coverage of these problems are:
- **Wave equation using Finite-Difference method.**
    ## $\frac{\partial^2 U(x,t)}{\partial t^2}=c^2\frac{\partial^2 U(x,t)}{\partial x^2}$ ##

- **Heat equation using Forward-Difference method.**
    ## $\frac{\partial U(x,t)}{\partial t}=c^2\frac{\partial^2 U(x,t)}{\partial x^2}$ ##

- **Laplace's equation using Dirichlet method.**
    ## $\frac{\partial^2 U(x,y)}{\partial x^2}+\frac{\partial^2 U(x,y)}{\partial y^2}=0$ ##

- **Poisson's equation using Finite-Difference method.**
    ## $\frac{\partial^2 U(x,y)}{\partial x^2}+\frac{\partial^2 U(x,y)}{\partial y^2}=F(x,y)$ ##
This app build in Visual Studio 2017 CE.<br>
Use libraries :
1. mXparser(free version/NON-COMMERCIAL USE) by Mariusz Gromada as math expression parser.
2. ProEssentials Gigasoft(free version/evaluating) for Viewing graph 3D.<br>
Download sourcecode and app on:
https://github.com/nix97/PDEs/releases/download/PDE/PDEs.Solver.zip
<br><br>

## 2. Wave Equation
**Wave equation using Finite-Difference method.**
  ## $\frac{\partial^2 U(x,t)}{\partial t^2}=c^2\frac{\partial^2 U(x,t)}{\partial x^2}$ ## 
<br> 
This app build in Matlab 2016a(GUI version).<br>
Download sourcecode on:<br>
https://github.com/nix97/PDEs/releases/download/PDE2/Wave.Equation.zip<br><br>

## 3. Wave Equation py
**Wave equation using Finite-Difference method.**
  ## $\frac{\partial^2 U(x,t)}{\partial t^2}=c^2\frac{\partial^2 U(x,t)}{\partial x^2}$ ##
<br>
This app build in PyCharm 2022 CE. <br>
Use lib:<br>
1. pymep as math parser to input math equation at runtime.<br>
2. plotly as 3D(Surface) graph to display on browser.<br>

## 4. Solution of a System of PDEs in 1D with Finite Difference method
To approximate the solution of the PDEs System using the Finite Difference
method, calculate the values of u (as unknown function) on the position x and at the time t on a given interval.<br>
For example, Reaction-Diffusion System as a System of PDEs(Partial Differential
Equations) with two equations, as shown below:<br>
## $\frac{\partial u}{\partial t}=0.024 \frac{\partial^2u_1}{\partial x^2}-F(u_1-u_2)$ <br><br> $\frac{\partial u}{\partial t}=0.170\frac{\partial^2 u_2}{\partial x^2}+F(u_1-u_2)$ <br>
with known IC & BC <br>
For completely on the file pdf on folder SystemPDEsReactionDiffusion.<br>
If you want to download this subject only(not all on repo PDEs), at:
https://github.com/nix97/PDEs/releases/download/PDEsSysv1.0/SystemPDEsReactionDiffusion.rar<br>

## 5. Simulation of Electromagnetic Waves in Two Spatial Dimensions Using the FDTD Method
To solve Maxwell's equation using the Finite Difference method.
Variables to determine are Electric field in z-direction (Ez) and Magnetic field B (Bx on y-direction, By on x-direction) on the plane(x,y) at the final time t.<br><br>
**Maxwell's equation:**<br>
- $\nabla.E=0 \ \ \ \ \ where \ \nabla \ is \ Laplace \ operator, \ E \ is \ electric \ field$
- $\nabla.B=0 \ \ \ \ \ where \ B \ is \ magnetic \ field \ (Gauss's\ law)$
- $\nabla \times E=-\frac{\partial B}{\partial t} \ \ \ \ .... (1) \ \ \ where \ t \ is \ time \ (Faraday's \ law)$
- $\nabla \times B=\mu \ \epsilon \ \frac{\partial E}{\partial t} \ \ \ \ ....(2) \ \ \ where\ \mu  \ is  \ magnetic \ permeability, \ \ \epsilon \ is \ electric \ permitivity  $<br>
  
For completely on the file pdf on folder ElectromagneticWave.<br>
If you want to download this subject only(not all on repo PDEs), at:
https://github.com/nix97/PDEs/releases/download/ElectromagneticWaveV1.0/ElectromagneticWave.rar



