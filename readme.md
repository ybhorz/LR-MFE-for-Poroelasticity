# Reproducibility Information 

*A quasi-pressure-robust and locking-free finite element method for poroelasticity problems*

**Authors** 	
- Bohan Yang
- Hongpeng Li

**Corresponding Author**  
- Hongxing Rui <hxrui@sdu.edu.cn>

## Numerical Experiment

### Experiment 1

#### Convergence Rate

`test1_1.m`

`test1_result\eRate_form.m`

###### Parameter Setting

```matlab
domn = [0,1,0,1]; nSubs = [8,16,32,64,128];
EgDire = [2,3,4]; EgNeum = 1;
lmd = 1; mu = 1; alph = 1; c0 = 1; k = 1;
vu = 0.1; vp = [];
test = 'test1'; method = []; index = [];

ux = 'vu*sin(pi*x)*(1-cos(pi*y))';
uy = 'vu*(1-cos(2*pi*x))*sin(pi/2*y)';
p = 'vp*cos(pi*x)*cos(pi*y)';
```

###### LR-MFE under low pressure

```matlab
vp = 1; method = 'LR'; index = '1';
```

###### LR-MFE under high pressure

```matlab
vp = 1e4; method = 'LR'; index = '2';
```

#### Error Comparison under High Pressure

`test1_1.m`

`test1_result\eRate_figure.m`

###### Parameter Setting

```matlab
domn = [0,1,0,1]; nSubs = [8,16,32,64,128];
EgDire = [2,3,4]; EgNeum = 1;
lmd = 1; mu = 1; alph = 1; c0 = 1; k = 1;
vu = 0.1; vp = [];
test = 'test1'; method = []; index = [];

ux = 'vu*sin(pi*x)*(1-cos(pi*y))';
uy = 'vu*(1-cos(2*pi*x))*sin(pi/2*y)';
p = 'vp*cos(pi*x)*cos(pi*y)';
```

###### BR-MFE

```matlab
vp = 1e4; method = 'BR'; index = '2';
```

###### CR-MFE

```matlab
vp = 1e4; method = 'CR'; index = '2';
```

###### BDM-MFE

```matlab
vp = 1e4; method = 'DG'; index = '2';
```

#### Evolution of Error w.r.t Pressure

`test1_2.m`

`test1_result\pRob_output.m`

###### Parameter Setting

```matlab
domn = [0,1,0,1]; nSub = 100;
EgDire = [2,3,4]; EgNeum = 1;
lmd = 1; mu = 1; alph = 1; c0 = 1; k = 1;
vu = 0.1; vps = 10.^(0:6);
test = 'test1'; method = [];

ux = sprintf('%.1g*sin(pi*x)*(1-cos(pi*y))',vu);
uy = sprintf('%.1g*(1-cos(2*pi*x))*sin(pi/2*y)',vu);
p = 'vp*cos(pi*x)*cos(pi*y)';
```

###### LR-MFE

```matlab
method = 'LR';
```

###### BR-MFE

```matlab
method = 'BR';	
```
###### CR-MFE

```matlab
method = 'CR';	
```
###### BDM-MFE

```matlab
method = 'DG';	
```

### Experiment 2

`test2.m`

`test2_result\eRate_form.m`

###### Parameter Setting

```matlab
domn = [0,1,0,1]; nSubs = [8,16,32,64,128];
EgDire = [2,3,4]; EgNeum = 1;
lmd = 1; mu = 1; alph = 1; c0 = 1; k = [];
vu = 0.1; vp = 1e4;
test = 'test2'; method = 'LR'; post = []; index = [];

ux = 'vu*sin(pi*x)*(1-cos(pi*y))';
uy = 'vu*(1-cos(2*pi*x))*sin(pi/2*y)';
p = 'vp*cos(pi*x)*(1+cos(pi*y))';
```

###### Post-Processing 1

```matlab
k = 1; post = 1; index = '1';
```

###### Post-Processing 2

```matlab
k = 1; post = 2; index = '1';
```

###### No Post-Processing under low permeability

```matlab
k = 1e-6; post = 0; index = '2';
```

###### Post-Processing 2 under low permeability

```matlab
k = 1e-6; post = 2; index = '2';
```

### Experiment 3

#### Convergence Rate under Large Lambda

`test3_1.m`

`test3_result\eRate_form.m`

#### Error Evolution w.r.t Lambda

`test3_2.m`

`test3_result\eEvo_figure.m`

### Experiment 4

#### Cantilever Bracket Problem

`test4_1.m`

#### Barry and Mercer Problem

`tes4_2.m`

## Appendix

`FEM_Package`:  basic components for the finite element method.

`Biot_LR.m`, `Biot_BR.m`, `Biot_CR.m`, `Biot_DG.m`:  Solve the Biot's equation by using LR-MFE, BR-MFE, CG-MFE and DG-MFE methods.

**Parameters:**  
- `domn`: `[xmin,xmax,ymin,ymax]`  
- `nSub`:  Controls the size of subdivisions  
- `EgDire, EgNeum`: Dirichlet boundary, Neumann boundary. Integer 1-4 for each side  
	- 1: top side  
	- 2: right side  
	- 3: bottom side  
	- 4: left side  
- `lmd`: lame constant  
- `mu`: lame constant  
- `alph`: biot-willis parameter  
- `c0`: constrained specific storage coefficient  
- `k`: dynamic permeability  
- `ux`: displacement in x-direction  
- `uy`: displacement in y-direction  
- `p`: pressure  
- `post`: post-processing. Integer 1, 2 for post-processing 1, 2. Only used in `Biot_LR.m`.  
