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

function [P,Cohe,sq]=TwoStepWalkerRandomComb(t,Ncase);
//t = 20;
N = 2*t+2
//Ncase = "H2";
if Ncase ~= "C" then;
    t = t/2;
    rho = zeros(N,N);
    rho(N/2,N/2) = 1;    
    [k1,k2,sq]=RandomKrausWalker(N,0.5);
    P = zeros(N,t+1);
    Cohe = zeros(t+1,1);
    P(:,1) = diag(rho);
else 
    P = zeros(N,t+1);
    Cohe = zeros(t+1,1);
    P(N/2,1) = 1; 
    sq = 0;
end 


for k=2:t+1;
    if Ncase ~= "C" then;
        [k1,k2,sq]=RandomKrausWalker(N,0.5);
        if k<t*0.9 then
            ti = 2*t -(2*k+4);
            tf = 2*t + 2*k+4 ; 
            rho(ti:tf,ti:tf) = k1(ti:tf,ti:tf)*rho(ti:tf,ti:tf)*k1(ti:tf,ti:tf)' + k2(ti:tf,ti:tf)*rho(ti:tf,ti:tf)*k2(ti:tf,ti:tf)';//+ c*rho*c' ;
        else
            rho = k1*rho*k1' + k2*rho*k2';//+ c*rho*c' ;
        end
 //   pause
        P(1:2:$,k) = diag(rho)(N/4+1:3*N/4);
        Cohe(k) = sum(abs(rho))-1;
    else// 
        P(:,k) = PasoCwalk(P(:,k-1),0.5,0.5); 
    end 
end

end
//
t = 500;
nr = 201;
disp(t,nr)
//
m1S = zeros(t+1,nr+1)*%nan;
m2S = zeros(t+1,nr+1)*%nan;
m3S = zeros(t+1,nr+1)*%nan;
m4S = zeros(t+1,nr+1)*%nan;

Allsq = zeros(t+1,nr);

Cohe = zeros(t+1,nr+1)*%nan;

[Pc, Chc, sq] = TwoStepWalkerRandomComb(t,"C");
[x,m1,m2,m3,m4] = variancewalker(Pc);
//fprintfMat("../Randomdata/DProbC.dat",[x',real(Pc)],"%8e")
AllPs = 0;
for cont=1:nr;
    disp(cont/nr)
    [Ps,Chs,sq] = TwoStepWalkerRandomComb(t,"S");
    [x,m1s,m2s,m3s,m4s] = variancewalker(Ps);

    m1S(1:2:$,cont) = real(m1s)';
    m2S(1:2:$,cont) = real(m2s)';
    m3S(1:2:$,cont) = real(m3s)';
    m4S(1:2:$,cont) = real(m4s./(m2s.^2))';
    Cohe(1:2:$,cont) = real(Chs)';
    Allsq(:,cont) = sq';    
    AllPs = AllPs + real(Ps)/nr;
 //   fprintfMat(msprintf("../Randomdata/DProbQ%g.dat",cont),[x',real(Ps)],"%8e")
    
   
end

   fprintfMat(msprintf("../Randomdata/AllRandomDProbQ%g.dat",nr),[x',AllPs],"%8e")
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
//fprintfMat("../Randomdata/m1.dat",[tv' m1' m1S],"%6e")
//fprintfMat("../Randomdata/m2.dat",[tv' m2' m2S],"%6e")
//fprintfMat("../Randomdata/m3.dat",[tv' m3' m3S],"%6e")
//fprintfMat("../Randomdata/m4.dat",[tv' m4' m4S],"%6e")
//fprintfMat("../Randomdata/Cohe.dat",[tv' (tv.*0)' Cohe],"%6e")
//fprintfMat("../Randomdata/Secuencia2.dat",[x(1:2:$)' Allsq],"%6e")
//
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

