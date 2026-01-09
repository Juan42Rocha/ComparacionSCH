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

function [P,Cohe]=TwoStepWalkerMoreSuperPos(t,Ncase,theta);
//t = 20;
N = 2*t+2
//Ncase = "H2";

if Ncase ~= "C" then;
    t = t/2;
    rho = zeros(N,N);
    rho(N/2,N/2) = 1;    
    [k1,k2]=GeneralKrausWalker(N,0.5,0,theta);
    P = zeros(N,t+1);
    Cohe = zeros(t+1,1);
    P(:,1) = diag(rho);
else 
    P = zeros(N,t+1);
    Cohe = zeros(t+1,1);
    P(N/2,1) = 1; 
end 


for k=2:t+1;
disp(k,t+1)
    if Ncase ~= "C" then;
        if k<t*0.9 then
            ti = 2*t -(2*k+4);
            tf = 2*t + 2*k+4 ; 
            rho(ti:tf,ti:tf) = k1(ti:tf,ti:tf)*rho(ti:tf,ti:tf)*k1(ti:tf,ti:tf)' + k2(ti:tf,ti:tf)*rho(ti:tf,ti:tf)*k2(ti:tf,ti:tf)';//+ c*rho*c' ;
        else
            rho = k1*rho*k1' + k2*rho*k2';//+ c*rho*c' ;
        end
//pause
        P(1:2:$,k) = diag(rho)(N/4+1:3*N/4);
        Cohe(k) = sum(abs(rho))-1;
    else// 
        P(:,k) = PasoCwalk(P(:,k-1),0.5,0.5); 
    end 

end
end
function F = DFTM(N)
    F = zeros(N, N);

    for k = 0:N-1
        for n = 0:N-1
            F(k+1, n+1) = exp(-%i*2*%pi*k*n/ N); 
        end
    end

endfunction
//
t = 500;
//

dtheta = %pi/32;
num = [0 32]
m1S = zeros(t+1,int(%pi/dtheta)+1)*%nan;
m2S = zeros(t+1,int(%pi/dtheta)+1)*%nan;
m3S = zeros(t+1,int(%pi/dtheta)+1)*%nan;
m4S = zeros(t+1,int(%pi/dtheta)+1)*%nan;

Cohe = zeros(t+1,int(%pi/dtheta)+1)*%nan;

[Pc, Chc] = TwoStepWalkerMoreSuperPos(t,"C",0);
[x,m1,m2,m3,m4] = variancewalker(Pc);
//fprintfMat("../Generaldata/DProbCL.dat",[x',real(Pc)],"%8e")
cont = 1;
for theta=1:2;//:dtheta:%pi;
    disp(theta)
    [Ps,Chs] = TwoStepWalkerMoreSuperPos(t,"S",num(theta)*dtheta);
    [x,m1s,m2s,m3s,m4s] = variancewalker(Ps);

    m1S(1:2:$,cont) = real(m1s)';
    m2S(1:2:$,cont) = real(m2s)';
    m3S(1:2:$,cont) = real(m3s)';
    m4S(1:2:$,cont) = real(m4s./(m2s.^2))';
    Cohe(1:2:$,cont) = real(Chs)';

//fprintfMat(msprintf("../Generaldata/DProbQ%1.0fpi32.dat",num(theta)),[x',real(Ps)],"%8e")
    cont = cont + 1;
pause
end

//Ps = TwoStepWalkerMoreSuperPos(t,"S",%pi);
//[x,m1s,m2s,m3s,m4s] = variancewalker(Ps);
//    
//fprintfMat(msprintf("../Generaldata/DProbQPi.dat",theta),[x',real(Ps)],"%7e")
//
//m1S(1:2:$,cont) = real(m1s)';
//m2S(1:2:$,cont) = real(m2s)';
//m3S(1:2:$,cont) = real(m3s)';
//m4S(1:2:$,cont) = real(m4s)';


//pause

tv = [0:t];
//fprintfMat("../Generaldata/m1kpi2L.dat",[tv' m1' m1S],"%6e")
//fprintfMat("../Generaldata/m2kpi2L.dat",[tv' m2' m2S],"%6e")
//fprintfMat("../Generaldata/m3kpi2L.dat",[tv' m3' m3S],"%6e")
//fprintfMat("../Generaldata/m4kpi2L.dat",[tv' m4' m4S],"%6e")
//fprintfMat("../Generaldata/Cohepi2L.dat",[tv' (tv.*0)' Cohe],"%6e")
//
//fprintfMat("../data/DPC.dat",[x',Pc],"%6e")
//fprintfMat("../data/DPH.dat",[x',Ph],"%6e")


