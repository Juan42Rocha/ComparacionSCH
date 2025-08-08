//
// Vamos acomparar el caminante aleatorio cada dos pasos 
// con la extenesion cuantica globla 
// 
// el camiante clasico discreto tiene la evolucion 
// 
//                    1
//               0.5  x   0.5
//          0.25  x  0.5   x  0.25	
//   0.125  x  0.375  x  0.375  x  0.125
// 
// Nos vamos a quedar con los tiempos pares  
//                    1
//          0.25  x  0.5   x  0.25	
//

exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)

function [P]=TwoStepWalker(t,Ncase);
//t = 20;
N = 2*t+2
//Ncase = "H2";

if Ncase ~= "C" then;
    t = t/2;
    rho = zeros(N,N);
    rho(N/2,N/2) = 1;    
    [k1,k2,c]=KrausLWalker(N,0.75,Ncase);
    
    P = zeros(N,t+1);
    P(:,1) = diag(rho);
else 
    P = zeros(N,t+1);
    P(N/2,1) = 1; 
end 


for k=2:t+1;
    if Ncase ~= "C" then;
        rho = k1*rho*k1' + k2*rho*k2'+ c*rho*c' ;
//pause
        P(1:2:$,k) = diag(rho)(N/4+1:3*N/4);
    else// 
        P(:,k) = PasoCwalk(P(:,k-1),0.5,0.5); 
    end 

end
end
//
t = 40;
//
Ps = TwoStepWalker(t,"S");
[x,m1,vars,m3,m4] = variancewalker(Ps);

Pc = TwoStepWalker(t,"C");
[x,m,varc,m3,m4] = variancewalker(Pc);

Ph = TwoStepWalker(t,"H2");
[x,m,varh,m3,m4] = variancewalker(Ph);

tv = [0:t];

varS = varc*%nan;
varS(1:2:$) = vars;

varH = varc*%nan;
varH(1:2:$) = varh;
pause
//fprintfMat("../data/varSCH.dat",[tv' varS' varc' varH'],"%6e")
//
//fprintfMat("../data/DPS.dat",[x',Ps],"%6e")
//fprintfMat("../data/DPC.dat",[x',Pc],"%6e")
//fprintfMat("../data/DPH.dat",[x',Ph],"%6e")


function F = DFTM(N)
    F = zeros(N, N);

    for k = 0:N-1
        for n = 0:N-1
            F(k+1, n+1) = exp(-%i*2*%pi*k*n/ N); 
        end
    end

endfunction

