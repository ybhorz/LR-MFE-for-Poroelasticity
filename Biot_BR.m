function Err = Biot_BR(Domn,Parm,Sol,post)
%% unifrom-triangulation
domn = Domn.domn;
nSub = Domn.nSub;
[node,elem,edge,conn,elemCn] = genTri(domn,nSub);
nNode = size(node,2); nElem = size(elem,2); nEdge = edge.nConn; nConn = conn.nConn;

EgDire = Domn.EgDire; EgNeum = Domn.EgNeum;
%% Real solution
lmd = Parm.lmd; mu = Parm.mu; alph = Parm.alph; c0 = Parm.c0; k = Parm.k;

syms x y;
var = [x;y];

eval(['ux = Fcn(var,', Sol.ux, ');']);
eval(['uy = Fcn(var,', Sol.uy, ');']);
u = [ux;uy];

eval(['p = Fcn(var,', Sol.p, ');']);
z = [p.dif([1;0])*(-k);p.dif([0;1])*(-k)];

uxFun = ux.getFun;
uyFun = uy.getFun;
pFun = p.getFun;

fx = - ux.dif([2;0]) * (lmd+2*mu) - ux.dif([0;2]) * mu - uy.dif([1;1]) * (lmd+mu) + p.dif([1;0]) * alph;
fy = - uy.dif([0;2]) * (lmd+2*mu) - uy.dif([2;0]) * mu - ux.dif([1;1]) * (lmd+mu) + p.dif([0;1]) * alph;
g = p * c0 + ux.dif([1;0]) * alph + uy.dif([0;1]) * alph - p.dif([2;0]) * k - p.dif([0;2]) * k;
%% transformation
syms l m x1 x2 x3 y1 y2 y3;
refVar = [l;m];

tf = Tf;
tf.refVar = [l;m];
tf.orgVar = [x;y];
tf.parm = [x1,x2,x3;y1,y2,y3];
B = [x2-x1, x3-x1; y2-y1, y3-y1];
b = [x1;y1];
tf.toRef = B * tf.refVar + b;
tf.toOrg = B \ (tf.orgVar - b);

syms s;
tfI = Tf;
tfI.refVar = s;
tfI.orgVar = [x;y];
tfI.parm = [x1,x2;y1,y2];
tfI.toRef = [(x2-x1)/2*s+(x2+x1)/2;
            (y2-y1)/2*s+(y2+y1)/2];
%% Mesh
msh = Msh;
msh.node = node;
msh.elem = elem;
msh.edge = edge;
msh.conn = conn;
msh.tf = tf;
msh.tfI = tfI;
msh.gInt = GInt("D2P4");
msh.gIntI = GInt("D1P5");
msh.check;
%% Finite element space: P0
P0 = FE;
P0.nNode = nElem;
P0.elem = 1:nElem;
org = msh.tf.getOrg;
P0.node = zeros([2,nElem]);
for iElem = 1:nElem
    parm = node(:,elem(:,iElem));
    P0.node(:,iElem) = org([1/3;1/3],parm);
end
P0.base = Base(refVar,1,1);
P0.tf = tf; P0.baseTf = 1;
%% Finite element space: P1
P1 = FE;
P1.nNode = nNode;
P1.node = node;
P1.elem = elem;
P1.edge = edge;
P1.base = Base(refVar,[1-l-m,l,m],eye(3));
P1.tf = tf; P1.baseTf = ones(1,P1.nBase);
%% Finite element space: BR
BR = FE;
BR.nNode = conn.nConn;
BR.elem = elemCn;
BR.node = (node(:,conn.node(1,:)) + node(:,conn.node(2,:)))/2;
BR.edge = edge;
BR.edge.node = (1:nEdge);
baseFs = [0,3*l*m,-6*(1-l-m)*m;
          -6*(1-l-m)*l,3*l*m,0];
BR.base = Base(refVar,baseFs,eye(3));

BRTf(1:3) = tf;
Binv = inv(B);
BBinv = Binv*(Binv.');
n1 = [0;-1];
n2 = [sqrt(2)/2;sqrt(2)/2];
n3 = [-1;0];
BRTf(1).orgCoef = 1/(det(B)*(n1.')*BBinv*n1) * (Binv.');
BRTf(2).orgCoef = 1/(det(B)*(n2.')*BBinv*n2) * (Binv.');
BRTf(3).orgCoef = 1/(det(B)*(n3.')*BBinv*n3) * (Binv.');

BR.tf = BRTf;
BR.baseTf = 1:3;
%% Finite element space: RT0
RT0 = FE;
RT0.nNode = conn.nConn;
RT0.node = (node(:,conn.node(1,:))+node(:,conn.node(2,:)))/2;
RT0.elem = elemCn;
RT0.edge = edge;
RT0.edge.node = 1:nEdge;
RT0.base = Base(refVar,[1,0,l;0,1,m],[0,-1,1;0,0,1;-1,0,1]');
RTtf = tf;
RTtf.refCoef = RTtf.getJdet.fun * inv(B);
RTtf.orgCoef = 1/RTtf.getJdet.fun * B;
RT0.tf = RTtf; RT0.baseTf = ones(1,RT0.nBase);
%% Finite element space
Uh1 = P1.^2;
UhB = BR;
Zh = RT0;
Ph = P0;
%% Varitional equation
iu1 = 1; iuB = 2; iz = 3; ip = 4;
d0ux = [0,nan;0,nan]; d0uy = [nan,0;nan,0];
dxux = [1,nan;0,nan]; dyux = [0,nan;1,nan];
dxuy = [nan,1;nan,0]; dyuy = [nan,0;nan,1];
d0zx = [0,nan;0,nan]; d0zy = [nan,0;nan,0];
divu = [1,0;0,1]; divz = [1,0;0,1];
d0p = [0;0]; dxp = [1;0]; dyp = [0;1];

Auv(1:8) = DLF;
Auv(1) = DLF(Fcn(var,lmd+2*mu),1,1,dxux,dxux);
Auv(2) = DLF(Fcn(var,mu),1,1,dyux,dyux);
Auv(3) = DLF(Fcn(var,mu),1,1,dyux,dxuy);
Auv(4) = DLF(Fcn(var,lmd),1,1,dxux,dyuy);
Auv(5) = DLF(Fcn(var,lmd+2*mu),1,1,dyuy,dyuy);
Auv(6) = DLF(Fcn(var,mu),1,1,dxuy,dxuy);
Auv(7) = DLF(Fcn(var,mu),1,1,dxuy,dyux);
Auv(8) = DLF(Fcn(var,lmd),1,1,dyuy,dxux);

Bpv = DLF(Fcn(var,-alph),1,1,d0p,divu);

Azw(1) = DLF(Fcn(var,1/k),1,1,d0zx,d0zx);
Azw(2) = DLF(Fcn(var,1/k),1,1,d0zy,d0zy);

Bpw = DLF(Fcn(var,-1),1,1,d0p,divz);

Buq = DLF(Fcn(var,alph),1,1,divu,d0p);

Bzq = DLF(Fcn(var,1),1,1,divz,d0p);

Apq = DLF(Fcn(var,c0),1,1,d0p,d0p);

Fv(1) = SLF(fx,1,d0ux);
Fv(2) = SLF(fy,1,d0uy);

Gq = SLF(g,1,d0p);

% Normal vector.
nm(1) = Fcn;
nm(1).var = [x;y];
nm(1).parm = [x1,x2;y1,y2];
nm(1).fun = 1/sqrt((x2-x1)^2+(y2-y1)^2) * (y2-y1);
nm(2) = Fcn;
nm(2).var = [x;y];
nm(2).parm = [x1,x2;y1,y2];
nm(2).fun = - 1/sqrt((x2-x1)^2+(y2-y1)^2) * (x2-x1);

% Neuman boundary condition.
Fv(3) = SLF;
Fv(3).load = nm(1).*ux.dif([1;0])*(lmd+2*mu) + nm(2).*ux.dif([0;1])*mu + nm(1).*uy.dif([0;1])*lmd + nm(2).*uy.dif([1;0])*mu - nm(1).*p*alph;
Fv(3).tstOrd = d0ux;
Fv(3).type = "edge";
Fv(3).domn = find(ismember(msh.edge.type,EgNeum));

Fv(4) = SLF;
Fv(4).load = nm(2).*uy.dif([0;1])*(lmd+2*mu) + nm(1).*uy.dif([1;0])*mu + nm(2).*ux.dif([1;0])*lmd + nm(1).*ux.dif([0;1])*mu - nm(2).*p*alph;
Fv(4).tstOrd = d0uy;
Fv(4).type = "edge";
Fv(4).domn = find(ismember(msh.edge.type,EgNeum));

Gz(1) = SLF;
Gz(1).load = -nm(1).*p;
Gz(1).tstOrd = d0zx;
Gz(1).type = "edge";
Gz(1).domn = find(ismember(msh.edge.type,EgNeum));

Gz(2) = SLF;
Gz(2).load = -nm(2).*p;
Gz(2).tstOrd = d0zy;
Gz(2).type = "edge";
Gz(2).domn = find(ismember(msh.edge.type,EgNeum));
%% Assmeble matrix
Stiff11 = assemble(msh,Uh1,Uh1,Auv,SLF.empty,"Integral",GInt('D2P1')); Stiff11 = sparse(Stiff11);
Stiff12 = assemble(msh,UhB,Uh1,Auv,SLF.empty,"Integral",GInt('D2P1'),"MatrixType","sparse"); Stiff12 = sparse(Stiff12);
Stiff13 = sparse(Uh1.nNode,Zh.nNode);
Stiff14 = assemble(msh,Ph,Uh1,Bpv,SLF.empty,"Integral",GInt('D2P1')); Stiff14 = sparse(Stiff14);
[~,Load1] = assemble(msh,FE.empty,Uh1,DLF.empty,Fv,"Integral",GInt('D2P4'));

Stiff21 = assemble(msh,Uh1,UhB,Auv,SLF.empty,"Integral",GInt('D2P1'),"MatrixType","sparse"); Stiff21 = sparse(Stiff21);
Stiff22 = assemble(msh,UhB,UhB,Auv,SLF.empty,"Integral",GInt('D2P2'),"MatrixType","sparse"); Stiff22 = sparse(Stiff22);
Stiff23 = sparse(UhB.nNode,Zh.nNode);
Stiff24 = assemble(msh,Ph,UhB,Bpv,SLF.empty,"Integral",GInt('D2P1')); Stiff24 = sparse(Stiff24);
[~,Load2] = assemble(msh,FE.empty,UhB,DLF.empty,Fv,"Integral",GInt('D2P4'));

Stiff31 = sparse(Zh.nNode,Uh1.nNode);
Stiff32 = sparse(Zh.nNode,UhB.nNode);
Stiff33 = assemble(msh,Zh,Zh,Azw,SLF.empty,"Integral",GInt('D2P2'),"MatrixType","sparse"); Stiff33 = sparse(Stiff33);
Stiff34 = assemble(msh,Ph,Zh,Bpw,SLF.empty,"Integral",GInt('D2P1')); Stiff34 = sparse(Stiff34);
[~,Load3] = assemble(msh,FE.empty,Zh,DLF.empty,Gz,"Integral",GInt('D2P4'));

Stiff41 = assemble(msh,Uh1,Ph,Buq,SLF.empty,"Integral",GInt('D2P1')); Stiff41 = sparse(Stiff41);
Stiff42 = assemble(msh,UhB,Ph,Buq,SLF.empty,"Integral",GInt('D2P1')); Stiff42 = sparse(Stiff42);
Stiff43 = assemble(msh,Zh,Ph,Bzq,SLF.empty,"Integral",GInt('D2P1')); Stiff43 = sparse(Stiff43);
Stiff44 = assemble(msh,Ph,Ph,Apq,SLF.empty,"Integral",GInt('D2P1')); Stiff44 = sparse(Stiff44);
[~,Load4] = assemble(msh,FE.empty,Ph,DLF.empty,Gq,"Integral",GInt('D2P4'));
%% Dirichlet boundary condition
% type 1: y = 1
% type 2: x = 1
% type 3: y = 0 
% type 4: x = 0

uxBd = uxFun; 
uyBd = uyFun; 

for iEdge = 1:Uh1.nEdge 
    for iNode = 1:2
        I = Uh1.edge.node(iNode,iEdge);
        coord = Uh1.node(:,I);
        if ismember(Uh1.edge.type(iEdge),EgDire)
            Stiff11(I,:) = 0;
            Stiff11(I,I) = 1;
            Stiff12(I,:) = 0;
            Stiff14(I,:) = 0;
            Load1(I) = uxBd(coord);
        end
    end
    for iNode = 3:4
        I = Uh1.edge.node(iNode,iEdge);
        coord = Uh1.node(:,I);
        if ismember(Uh1.edge.type(iEdge),EgDire)
            Stiff11(I,:) = 0;
            Stiff11(I,I) = 1;
            Stiff12(I,:) = 0;
            Stiff14(I,:) = 0;
            Load1(I) = uyBd(coord);
        end
    end
end

for iEdge = 1:UhB.nEdge
    I = UhB.edge.node(iEdge);
    Stiff21(I,:) = 0;
    Stiff22(I,:) = 0;
    Stiff22(I,I) = 1;
    Stiff24(I,:) = 0;
    Load2(I) = 0;
end

znBd = -nm(1).*p.dif(dxp)*k - nm(2).*p.dif(dyp)*k;
znBd = znBd.getFun;
orgI = msh.tfI.getOrg;
JnormI = msh.tfI.getJnorm.getFun;

for iEdge = 1:Zh.nEdge
    EgParm = msh.node(:,msh.edge.node(:,iEdge));
    I = Zh.edge.node(iEdge);
    if ismember(Zh.edge.type(iEdge),EgDire)
        Stiff33(I,:) = 0;
        Stiff33(I,I) = 1;
        Stiff34(I,:) = 0;
        Load3(I) = msh.gIntI.getVal(@(t) znBd(orgI(t,EgParm),EgParm).* JnormI(t,EgParm));
    end
end

Stiff = [Stiff11,Stiff12,Stiff13,Stiff14;
        Stiff21,Stiff22,Stiff23,Stiff24;
        Stiff31,Stiff32,Stiff33,Stiff34;
        Stiff41,Stiff42,Stiff43,Stiff44];
Load = [Load1;Load2;Load3;Load4];
%% Solve equation
xh = full(Stiff\Load);

nTrlNodes = cumsum([0,Uh1.nNode,UhB.nNode,Zh.nNode,Ph.nNode]);
uh1 = xh(nTrlNodes(iu1)+1:nTrlNodes(iu1+1));
uhB = xh(nTrlNodes(iuB)+1:nTrlNodes(iuB+1));
zh = xh(nTrlNodes(iz)+1:nTrlNodes(iz+1));
ph = xh(nTrlNodes(ip)+1:nTrlNodes(ip+1));
%% Error norms
Uh = Uh1 + UhB; uh = [uh1;uhB];
eu_h0 = eNorm(msh,Uh,uh,u,{d0ux,d0uy}); 
eu_h1 = eNorm(msh,Uh,uh,u,{dxux,dyux,dxuy,dyuy});
ez_h0 = eNorm(msh,Zh,zh,z,{d0zx,d0zy});
ez_div = eNorm(msh,Zh,zh,z,divz);
ep_h0 = eNorm(msh,Ph,ph,p,d0p);

fprintf('h: %f e(u)_h0: %f e(u)_h1: %f e(z)_h0: %f e(z)_div: %f e(p)_h0: %f\n',msh.h,eu_h0,eu_h1,ez_h0,ez_div,ep_h0);
Err = table(eu_h0,eu_h1,ez_h0,ez_div,ep_h0);
end