function [L2,H1] = cutfem1d_error(sol,a,b,uExact,duExact)
%CUTFEM1D_ERROR Compute physical-domain L2 and H1-seminorm errors.
    N = round(1/sol.h); xbg = linspace(0,1,N+1)';
    qx = [-sqrt(3/5),0,sqrt(3/5)]; qw = [5/9,8/9,5/9];
    eL2 = 0; eH1 = 0;
    for e = sol.activeElements(:)'
        xl=xbg(e); xr=xbg(e+1); lo=max(xl,a); hi=min(xr,b);
        if hi<=lo, continue; end
        ids = [e,e+1]-sol.activeElements(1)+1;
        ue = sol.u(ids); uhprime = (ue(2)-ue(1))/sol.h;
        for q=1:3
            xx=(lo+hi)/2+(hi-lo)/2*qx(q);
            phi=[(xr-xx)/sol.h;(xx-xl)/sol.h];
            err = phi'*ue-uExact(xx);
            derr = uhprime-duExact(xx);
            w=qw(q)*(hi-lo)/2;
            eL2=eL2+w*err^2; eH1=eH1+w*derr^2;
        end
    end
    L2=sqrt(eL2); H1=sqrt(eH1);
end
