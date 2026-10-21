//
// Archivo de para generar datos de figuras del paper
//
// Vamos acomparar el caminante aleatorio perezoso 1/2 
// con su extensión cuántica
// 
// el camiante clasico discreto tiene la evolucion 
// 
//                  1
//          0.25   0.5    0.25	

exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)

function [P,Cohe]=TwoStepWalkerMoreSuperPos(t, Ncase, theta, nsave);
//t = 20;

N = 2*t+2
//Ncase = "H2";

if Ncase ~= "C" then;
    rho = zeros(N,N);
    rho(N/2,N/2) = 1;    
    [k1,k2]=GeneralKrausWalker(N,0.5,0,theta);
    P = zeros(N,t/nsave+1);
    Cohe = zeros(t/nsave+1,1);
    P(:,1) = diag(rho);
    //fprintfMat(msprintf("../Generaldata/Rho/RhoQ%1.3f-t%g-8vLazzy.dat",theta,0,nsave),rho,"%8e")
else 
    P = zeros(N,t/nsave+1);
    Cohe = zeros(t/nsave+1,1);
    P(N/2,1) = 1; 
    Pevol = P(:,1);  
end 


for k=2:t+1;
if (modulo(k-1,nsave)==0) then; mprintf("En curso %g de  %g\n",k,t+1);end
    if Ncase ~= "C" then;                        // Caso cuantico
        // Opera solo sobre el subespacio donde hay probabilidad 
        // en el primer 90% del tiempo
        if k<t*0.9 then                           
            ti = t -(k+4);
            tf = t + k+4 ; 
            rho(ti:tf,ti:tf) = k1(ti:tf,ti:tf)*rho(ti:tf,ti:tf)*k1(ti:tf,ti:tf)' + k2(ti:tf,ti:tf)*rho(ti:tf,ti:tf)*k2(ti:tf,ti:tf)';//+ c*rho*c' ;
        else
            rho = k1*rho*k1' + k2*rho*k2';//+ c*rho*c' ;
        end

//pause 
        if (modulo(k-1,nsave)==0) then
            P(:,k/nsave) = diag(rho);
            Cohe(k/nsave) = sum(abs(rho))-1;
      //      fprintfMat(msprintf("../Generaldata/Rho/RhoQ%1.3f-t%G-8vLazzy.dat",theta,k-1,nsave),abs(rho),"%8e")
        end
    else // Caso clasico 
        Pevol = PasoCwalk(Pevol,0.25,0.25); 
        if (modulo(k-1,nsave)==0) then
            P(:,k/nsave) = Pevol; 
        end
    end 

end
end

//=============================================================================//
// Numero de paos clasicos a realizar 

t = 500;          // pasos a realizar
nsave = 1;      // cada cuanto guardar datos
//

dphi = %pi/8;
num = [0:8]
cphi = [0.0:0.1:1];
phi = acos(cphi);



//m1S = zeros(t+1,int(%pi/dtheta)+1)*%nan;
m2S = zeros(t/nsave+1,int(size(cphi,2)))*%nan;
//m3S = zeros(t+1,int(%pi/dtheta)+1)*%nan;
//m4S = zeros(t+1,int(%pi/dtheta)+1)*%nan;

Cohe = zeros(t/nsave+1,int(size(cphi,2)));
tv = [0:t/nsave ];

mprintf("Clasico \n")

[Pc, Chc] = TwoStepWalkerMoreSuperPos(t,"C",0,nsave);
[x,m1,m2,m3,m4] = variancewalker(Pc);
//fprintfMat("../Generaldata/DProbCLazzy.dat",[x',real(Pc)],"%8e")

cont = 1;
mprintf("\n Ttotot = %g \n\n",t)

for iphi=1:11;//:dtheta:%pi;
    mprintf("\n phi = %g , idx %g \n\n",phi(iphi),iphi)
    [Ps,Chs] = TwoStepWalkerMoreSuperPos(t,"S",phi(iphi),nsave);
    [x,m1s,m2s,m3s,m4s] = variancewalker(real(Ps));
   // m1S(1:2:$,cont) = real(m1s)';
    m2S(:,iphi)  = real(m2s)';
    Cohe(:,iphi) = real(Chs)';
   // m3S(1:2:$,cont) = real(m3s)';
   // m4S(1:2:$,cont) = real(m4s./(m2s.^2))';
   // Cohe(1:2:$,cont) = real(Chs)';

// Comentada para ver solo coherencia
fprintfMat(msprintf("../Generaldata/DProbQC%1.2f0.0-0.1-1vLazzy.dat",phi(iphi)),[x',real(Ps)],"%8e")

//fprintfMat(msprintf("../Generaldata/testm2Q%1.0fpi8L.dat",num(theta)),[t',real(m2S)],"%8e")
//fprintfMat(msprintf("../Generaldata/testm4Q%1.0fpi8L.dat",num(theta)),[t',real(m3S)],"%8e")
    cont = cont + 1;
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
//fprintfMat("../Generaldata/m1kpi2L.dat",[tv' m1' m1S],"%6e")
// comentadas para ver solo coherencia
//fprintfMat("../Generaldata/m2kpi8vLazzy.dat",[tv' m2' m2S],"%6e")
fprintfMat("../Generaldata/m2CphiCercaRy0.92-0.01-1vLazzy.dat",[tv' m2' m2S],"%6e")
fprintfMat("../Generaldata/CoherenciaCphiCercaRy0.92-0.01-1vLazzy.dat",[tv' Chc Cohe],"%6e")


//fprintfMat("../Generaldata/m3kpi2L.dat",[tv' m3' m3S],"%6e")
//fprintfMat("../Generaldata/m4kpi2L.dat",[tv' m4' m4S],"%6e")
//fprintfMat("../Generaldata/Cohepi2L.dat",[tv' (tv.*0)' Cohe],"%6e")
//
//fprintfMat("../data/DPC.dat",[x',Pc],"%6e")
//fprintfMat("../data/DPH.dat",[x',Ph],"%6e")

//exit
function F = DFTM(N)
    F = zeros(N, N);

    for k = 0:N-1
        for n = 0:N-1
            F(k+1, n+1) = exp(-%i*2*%pi*k*n/ N); 
        end
    end

endfunction

