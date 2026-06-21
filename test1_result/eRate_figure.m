fig = figure; 

file = 'eRate_LR_2';
load([file,'.mat']); eval(['eRate = ', file,';']);
loglog(1./eRate.nSub,eRate.eu_h1,"LineWidth",1,"Marker","o"); hold on;

file = 'eRate_BR_2';
load([file,'.mat']); eval(['eRate = ', file,';']);
loglog(1./eRate.nSub,eRate.eu_h1,"LineWidth",1,"Marker","square");

file = 'eRate_CR_2';
load([file,'.mat']); eval(['eRate = ', file,';']);
loglog(1./eRate.nSub,eRate.eu_h1,"LineWidth",1,"Marker","^");

file = 'eRate_DG_2';
load([file,'.mat']); eval(['eRate = ', file,';']);
loglog(1./eRate.nSub,eRate.eu_h1,"LineWidth",1,"Marker","diamond");

loglog(0.5.^(3:7),0.5e3*(0.25).^(3:7),'--+k',"LineWidth",1);
loglog(0.5.^(3:7),0.5e3*(0.5).^(3:7),'--*k',"LineWidth",1);

set(gca,'XDir','reverse');
axis([0.7/128,1.5/8,2e-2,1e3]);
xticks(1./eRate.nSub(end:-1:1)); yticks(10.^(-2:5));
xticklabels({'1/128','1/64','1/32','1/16','1/8'});
xlabel('$h$','Interpreter','latex');
ylabel('error');
legend('LR-MFE', 'BR-MFE', 'CR-MFE', 'BDM-MFE', '2-order', '1-order' ,'Location','eastoutside');