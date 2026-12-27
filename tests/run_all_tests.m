function run_all_tests()
%RUN_ALL_TESTS Regression tests for the 1D CutFEM implementation.
    fprintf('\nCutFEM-1D test suite\n');
    test_manufactured_solution();
    test_linear_exactness();
    test_symmetry_and_positive_definiteness();
    test_cut_position_robustness();
    fprintf('\nALL TESTS PASSED.\n');
end

function test_manufactured_solution()
    a=0.173; b=0.817; L=b-a;
    u=@(x) sin(pi*(x-a)/L);
    du=@(x) (pi/L)*cos(pi*(x-a)/L);
    f=@(x) (pi/L)^2*sin(pi*(x-a)/L);
    Ns=[20,40,80,160]; E=zeros(numel(Ns),2);
    for k=1:numel(Ns)
        sol=cutfem1d_poisson(Ns(k),a,b,f,0);
        [E(k,1),E(k,2)]=cutfem1d_error(sol,a,b,u,du);
    end
    rates=log(E(1:end-1,:)./E(2:end,:))/log(2);
    fprintf('  Manufactured solution: finest L2=%.3e, H1=%.3e\n',E(end,1),E(end,2));
    assert(all(diff(E(:,1))<0),'L2 error must decrease under refinement.');
    assert(all(diff(E(:,2))<0),'H1 error must decrease under refinement.');
    assert(rates(end,1)>1.5,'Expected close to second-order L2 convergence.');
    assert(rates(end,2)>0.8,'Expected close to first-order H1 convergence.');
end

function test_linear_exactness()
    a=0.137; b=0.863; u=@(x) 1+2*x;
    sol=cutfem1d_poisson(37,a,b,@(x) 0,u);
    err=max(abs(sol.u-u(sol.x)));
    assert(err<1e-10,'A linear manufactured solution should be reproduced to roundoff.');
    fprintf('  Linear patch test: max nodal error=%.2e\n',err);
end

function test_symmetry_and_positive_definiteness()
    a=0.217; b=0.763; f=@(x) ones(size(x));
    sol=cutfem1d_poisson(40,a,b,f,0);
    asym=norm(sol.K-sol.K','fro')/max(1,norm(sol.K,'fro'));
    assert(asym<1e-12,'The assembled matrix must be symmetric.');
    [~,p]=chol(full(sol.K));
    assert(p==0,'The stabilized stiffness matrix must be positive definite.');
    assert(~isempty(sol.ghostFaces),'Ghost penalty faces should be activated.');
    fprintf('  Symmetry/SPD: relative asymmetry=%.2e, chol passed\n',asym);
end

function test_cut_position_robustness()
    N=48; L=0.571; shifts=[0.003,0.007,0.011,0.015,0.019,0.023];
    conds=zeros(size(shifts)); errs=zeros(size(shifts));
    for k=1:numel(shifts)
        a=0.19+shifts(k); b=a+L;
        u=@(x) sin(pi*(x-a)/L);
        du=@(x) (pi/L)*cos(pi*(x-a)/L);
        f=@(x) (pi/L)^2*sin(pi*(x-a)/L);
        sol=cutfem1d_poisson(N,a,b,f,0);
        conds(k)=condest(sol.K);
        [errs(k),~]=cutfem1d_error(sol,a,b,u,du);
        assert(all(isfinite(sol.u)),'Solution must remain finite for all cut positions.');
    end
    assert(all(isfinite(conds)) && all(isfinite(errs)),'Robustness sweep produced non-finite values.');
    assert(max(errs)/min(errs)<8,'Error varies excessively across tested cut positions.');
    fprintf('  Cut-position sweep: L2 range=[%.3e, %.3e], condest range=[%.3e, %.3e]\n', ...
        min(errs),max(errs),min(conds),max(conds));
end
