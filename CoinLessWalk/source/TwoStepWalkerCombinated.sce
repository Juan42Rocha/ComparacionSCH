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

function [P]=TwoStepWalkerCombinated(t,Ncase,cut);
//t = 20;
N = 2*t+2
//Ncase = "H2";

if Ncase ~= "C" then;
    t = t/2;
    rho = zeros(N,N);
    rho(N/2,N/2) = 1;    
    [k1,k2]=CombinatedKrausWalker(N,0.5,cut);
    P = zeros(N,t+1);
    P(:,1) = diag(rho);
else 
    P = zeros(N,t+1);
    P(N/2,1) = 1; 
end 


for k=2:t+1;
    if Ncase ~= "C" then;
        rho = k1*rho*k1' + k2*rho*k2';//+ c*rho*c' ;
//pause
        P(1:2:$,k) = diag(rho)(N/4+1:3*N/4);
    else// 
        P(:,k) = PasoCwalk(P(:,k-1),0.5,0.5); 
    end 

end
end
//
t = 200;
//

Pc = TwoStepWalkerCombinated(t,"C");
[x,m1,m2,m3,m4] = variancewalker(Pc);
fprintfMat("../Combinateddata/DProbC.dat",[x',real(Pc)],"%8e")

for cut = 0:20
disp(cut)
m1S = zeros(t+1,1)*%nan;
m2S = zeros(t+1,1)*%nan;
m3S = zeros(t+1,1)*%nan;
m4S = zeros(t+1,1)*%nan;

Ps = TwoStepWalkerCombinated(t,"S",-cut);
[x,m1s,m2s,m3s,m4s] = variancewalker(Ps);
    
fprintfMat(msprintf("../Combinateddata/DProbQSm%g.dat",cut),[x',real(Ps)],"%8e")

m1S(1:2:$,1) = real(m1s)';
m2S(1:2:$,1) = real(m2s)';
m3S(1:2:$,1) = real(m3s)';
m4S(1:2:$,1) = real(m4s)';


//pause

tv = [0:t];
fprintfMat("../Combinateddata/m1Sm"+string(cut)+".dat",[tv' m1' m1S],"%6e")
fprintfMat("../Combinateddata/m2Sm"+string(cut)+".dat",[tv' m2' sqrt(real(m2S-m1S.^2))],"%6e")
fprintfMat("../Combinateddata/m3Sm"+string(cut)+".dat",[tv' m3' m3S],"%6e")
fprintfMat("../Combinateddata/m4Sm"+string(cut)+".dat",[tv' m4' m4S],"%6e")
//
//fprintfMat("../data/DPC.dat",[x',Pc],"%6e")
//fprintfMat("../data/DPH.dat",[x',Ph],"%6e")

end

function F = DFTM(N)
    F = zeros(N, N);

    for k = 0:N-1
        for n = 0:N-1
            F(k+1, n+1) = exp(-%i*2*%pi*k*n/ N); 
        end
    end

endfunction

