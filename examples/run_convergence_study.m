%RUN_CONVERGENCE_STUDY Reproduce the mesh-refinement experiment.
clear; clc;
a=0.173; b=0.817; L=b-a;
u=@(x) sin(pi*(x-a)/L);
du=@(x) (pi/L)*cos(pi*(x-a)/L);
f=@(x) (pi/L)^2*sin(pi*(x-a)/L);
Ns=[20,40,80,160,320];
E=zeros(numel(Ns),2);
for k=1:numel(Ns)
    sol=cutfem1d_poisson(Ns(k),a,b,f,0);
    [E(k,1),E(k,2)]=cutfem1d_error(sol,a,b,u,du);
end

rateL2=[NaN,log(E(1:end-1,1)./E(2:end,1))'/log(2)];
rateH1=[NaN,log(E(1:end-1,2)./E(2:end,2))'/log(2)];
T=table(Ns',1./Ns',E(:,1),rateL2',E(:,2),rateH1', ...
 'VariableNames',{'N','h','L2_error','L2_rate','H1_semi_error','H1_rate'});
disp(T);
figure; loglog(1./Ns,E(:,1),'-o',1./Ns,E(:,2),'-s','LineWidth',1.5);
grid on; xlabel('Mesh size h'); ylabel('Error');
legend('L2 error','H1 seminorm error','Location','northwest');
title('P1 CutFEM convergence for the 1D Poisson problem');
