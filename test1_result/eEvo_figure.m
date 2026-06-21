figure;

load('pRob_LR_1.mat'); 
loglog(pRob_LR_1,"vp","eu_h1","LineWidth",1,"Marker","o"); hold on;
load('pRob_BR_1.mat'); 
loglog(pRob_BR_1,"vp","eu_h1","LineWidth",1,"Marker","square");
load('pRob_CR_1.mat'); 
loglog(pRob_CR_1,"vp","eu_h1","LineWidth",1,"Marker","^");
load('pRob_DG_1.mat'); 
loglog(pRob_DG_1,"vp","eu_h1","LineWidth",1,"Marker","diamond");

axis([5e-1,2e6,2e-3,1e4]);
xticks(10.^(0:6)); yticks(10.^(-2:5));
xlabel('$\nu_p$','Interpreter','latex');
ylabel('error');
legend('LR-MFE', 'BR-MFE', 'CR-MFE', 'BDM-MFE','Location','northwest');
