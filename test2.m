%% Parameter Setting
domn = [0,1,0,1]; nSubs = [8,16,32,64,128];
EgDire = [2,3,4]; EgNeum = 1;
lmd = 1; mu = 1; alph = 1; c0 = 1; %k = 1;
vu = 0.1; vp = 1e4;
test = 'test2'; method = 'LR'; %post = 1; index = '1'; 

ux = 'vu*sin(pi*x)*(1-cos(pi*y))';
uy = 'vu*(1-cos(2*pi*x))*sin(pi/2*y)';
p = 'vp*cos(pi*x)*(1+cos(pi*y))';

%% Main 
Domn = struct('domn',domn,'nSub',[],'EgDire',EgDire,'EgNeum',EgNeum);
Parm = struct('lmd',lmd,'mu',mu,'alph',alph,'c0',c0,'k',k);
Sol = struct('ux',strrep(ux,'vu',num2str(vu)),...
    'uy',strrep(uy,'vu',num2str(vu)),'p',strrep(p,'vp',num2str(vp)));

eRate = table('Size',[length(nSubs),11],...
    'VariableTypes',repmat("double",[1,11]),...
    'VariableNames',{'nSub','eu_h0','ru_h0','eu_h1','ru_h1','ez_h0','rz_h0',...
    'ez_div','rz_div','ep_h0','rp_h0'});

for i = 1:length(nSubs)
    nSub = nSubs(i); Domn.nSub = nSub;
    eval(['Err = Biot_', method, '(Domn,Parm,Sol,post);'])
    eRate(i,1) = {nSub}; eRate(i,2:2:11) = Err;
    if i >= 2
        for j = 3:2:11
            eRate{i,j} = log(eRate{i-1,j-1}/eRate{i,j-1})/log(2);
        end
    end
end

eRate.Properties.Description = sprintf(['======== %s ========\n ',...
    'ux = %s\n uy= %s\n p = %s\n method: %s Postprocessing: %u index: %s \n ',...
    'lmd = %.1g mu = %.1g alph = %.1g c0 = %.1g k = %.1g vu = %.1g vp = %.1g'],...
    test,ux,uy,p,method,post,index,lmd,mu,alph,c0,k,vu,vp);

disp(eRate.Properties.Description);
disp(eRate);
%% Output
file = [test, '_result']; 
name = ['eRate_',method,'_','post',num2str(post),'_',index];
eval([name,' = eRate;']);
save([file,'\',name,'.mat'],name);