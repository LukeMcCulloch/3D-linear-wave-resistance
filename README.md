# 3D wave resistance BEM code with linearized free surface condition. 

[Here is the documentation](https://3d-linear-wave-resistance.readthedocs.io/en/latest/)

please note there is a nonlinear free surface wave resistance solver [here](https://github.com/LukeMcCulloch/3D-nonlinear-wave-resistance) - but it is unfinished!  There I need to update hull panels based on free surface panel heights, since they really move.

## tangential velocity 2
![](docs/vt2.png)

Here is a windows 11 workflow:

mingw32-make

./flowsolve.exe fifi.dat outputFileName Fr

where outputFileName a handle that will be used in generating various output files and Fr is the Froude number for the linear steady state wave drag prediciton.
