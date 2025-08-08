//
// Vamos acomparar el caminante aleatorio cada dos pasos 
// con la extenesion cuantica globla 
// 

exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)

function [Avar,Amean]=MoreSuperPos(p);
t = 50;
N = 2*t+2;
da = 0.1;

Avar = zeros(1,int(2*%pi/da+1));
Amean = zeros(1,int(2*%pi/da+1));
icont = 1;  
for phi=0;
  jcont = 1;
  for theta=0:da:2*%pi;
    [k1,k2] = GeneralKrausWalker(N,p,phi,theta);
    rho = zeros(N,N);
    rho(N/2,N/2) = 1;
    P  = zeros(N,t+1);
    P(:,1) = diag(rho);
    for k=2:t+1;
      rho = k1*rho*k1' + k2*rho*k2';// + c*rho*c' ;
      P(:,k) = diag(rho);
    end
    [x,m,var] = variancewalker(P(:,$))
    Avar(icont,jcont) = var;
    Amean(icont,jcont) = m;
    jcont = jcont +1;
  end
 // icont = icont +1;
end

end

[Avar,Amean] = MoreSuperPos(0.5)

pause
//fprintfMat("../Compdata/var/SCH2_"+msprintf("%4.2f",pn)+".dat",[tv' vars' varc' varh'],"%6e")
//
//fprintfMat("../Compdata/S/DP2_"+msprintf("%4.2f",pn)+".dat",[x',Ps],"%6e")
//fprintfMat("../Compdata/C/DP2_"+msprintf("%4.2f",pn)+".dat",[x',Pc],"%6e")
//fprintfMat("../Compdata/H/DP2_"+msprintf("%4.2f",pn)+".dat",[x',Ph],"%6e")
//
//fprintfMat("../Compdata/S/ReFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',real(Fs)],"%6e")
//fprintfMat("../Compdata/C/ReFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',real(Fc)],"%6e")
//fprintfMat("../Compdata/H/ReFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',real(Fh)],"%6e")
//
//fprintfMat("../Compdata/S/ImFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',imag(Fs)],"%6e")
//fprintfMat("../Compdata/C/ImFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',imag(Fc)],"%6e")
//fprintfMat("../Compdata/H/ImFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',imag(Fh)],"%6e")
//
//fprintfMat("../Compdata/S/AbsFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',abs(Fs)],"%6e")
//fprintfMat("../Compdata/C/AbsFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',abs(Fc)],"%6e")
//fprintfMat("../Compdata/H/AbsFFT2_"+msprintf("%4.2f",pn)+".dat",[fr',abs(Fh)],"%6e")



