//
// Vamos acomparar el caminante aleatorio cada dos pasos 
// con la extenesion cuantica globla 
// 

exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)

function [P]=LLW(t,Ncase,Pnm);
//t = 20;
N = 2*t+2
//Ncase = "H2";

if Ncase ~= "C" then;
//    t = t/2;
    rho = zeros(N,N);
    rho(N/2:N/2+1,N/2:N/2+1) = [1 0; 0 0];    
    [k1,k2,c]=KrausWalker(N,Pnm,Ncase);
    //[a,k2,c]=KrausWalker(N,Pnm,"H2");
    
    P = zeros(N,t+1);
    P(:,1) = diag(rho);
else 
    P = zeros(N,t+1);
    P(N/2:N/2+1,1) = [1 ; 0]; 
end 


for k=2:t+1;
    if Ncase ~= "C" then;
      //  if k<100 then
        rho = k1*rho*k1' + k2*rho*k2';// + c*rho*c' ;
      //  else
     //   rho = a*rho*a' + b*rho*b';// + c*rho*c' ;
     //   end
//pause
        P(:,k) = diag(rho);
    else// 
        P(:,k) = PasoCwalk(P(:,k-1),0.5-Pnm*0.5,0.5-Pnm*0.5); 
    end 

end
end
//

function F = DFTM(N)
    F = zeros(N, N);

    for k = 0:N-1
        for n = 0:N-1
            F(k+1, n+1) = exp(-%i*2*%pi*k*n/ N); 
        end
    end

endfunction



t = 200;
F = DFTM(t*2+2);
fr = [0:t*2+1]./(t*2+2)*2*%pi;
for pn = [0.5]
disp(pn)
Ps = LLW(t,"S",pn);
[x,m,vars] = variancewalker(Ps);

Pc = LLW(t,"C",pn);
[x,m,varc] = variancewalker(Pc);

Ph = LLW(t,"H2",pn);
[x,m,varh] = variancewalker(Ph);

tv = [0:t];

Fs = F*Ps;
Fc = F*Pc;
Fh = F*Ph;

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

end


