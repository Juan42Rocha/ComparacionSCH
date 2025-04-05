// ======================================================
// Dos caminantes perezosos con colisiones
// es posible hacer la versión clásica
// y las 4 cobinacione de los dos camiantes donde
// cada uno puede evolucionar con H o con S
// Estos camiantes replican (tratan al menos) la
// dinámica del modelo de Ising con la configuracion
// inicil     000 ... 01 .. 111
// con N/2 spins en estado 0  y N/2 en estado 1
// ======================================================

// ======================================================
// Liberia de cosas relacionadas al camianate 
exec('../../QInfLib/WkFunct.sci',-2)
// ======================================================



// ======================================================
// Parametros 
N = 10 ;        // Espacio accesible, con esto definimos que tan lento es         
Mts = 120;      // pasos de montecalro
//Hcase = "S";   // caso "S", "C", "H"

function [Cohere,ProbEq,DistW1]=twowalkers(N,Mts,Hcase);

Cohere = zeros(N*Mts+1,1);
ProbEq = zeros(N*Mts+1,1);
DistW1 = zeros(N,N*Mts+1);

// Proyector a de las coisiones
Tc = TmatColision(N);

if Hcase == "C" then
   t = TmatLazzyW((N-2)/N,1/N,N);
   T = Tc*(kron(t,eye(N,N))+kron(eye(N,N),t))/2;
   P  =ketWW(N/2,N,N)    // condicion incicial
   DistW1(:,1) = psutrace( vectokets(P),1,1,N);
   ProbEq(1) = 1-sum(DistW1(:,1));
else
   [K11,K12,K13,K21,K22,K23] = KraustwoLWalkers(N,Hcase,"H2");
   rho = kbW(N/2,N,N/2,N,N);+kbW(N/2+1,N,N/2,N,N);  // condicion inicial
   DistW1(:,1) = psutrace( vectokets(diag(rho),N),1,1,N);
   ProbEq(1) = 1-sum(DistW1(:,1));
   Cohere(1) = sum(abs(rho))-1;
end

// ======================================================
//  Evolucion
for k=1:N*Mts;
   if Hcase == "C" then
      P = T*P;
      DistW1(:,k+1) = psutrace( vectokets(P,N),1,1,N);
      ProbEq(k+1)   = 1-sum(DistW1(:,k+1));
   else
      nrho = K11*rho*K11'+K12*rho*K12'+K13*rho*K13'+K21*rho*K21'+K22*rho*K22'+K23*rho*K23';
      	   
      rho  = Tc*nrho*Tc'
      DistW1(:,k+1)  = psutrace( vectokets( diag(rho),N),1,1,N );
      ProbEq(k+1) = 1-sum(DistW1(:,k+1));
      Cohere(k+1) = sum(abs(rho))-1+ProbEq(k+1);
   end

end 

end

// ======================================================
// Desviaciones
[CoheC,ProbEC,DistC] = twowalkers(N,Mts,"C"); 
disp("Termino C")
[CoheS,ProbES,DistS] = twowalkers(N,Mts,"S"); 
disp("Termino S")
[CoheH,ProbEH,DistH] = twowalkers(N,Mts,"H");
disp("Termino H")

[x,m1,dh] = variancewalker(DistH);
[x,m1,dc] = variancewalker(DistC);
[x,m1,ds] = variancewalker(DistS);


// ======================================================
// save

t = [0:N*Mts]/N;

filename = "ProbN"+string(N)+"_Mts"+string(Mts)+".dat"
fprintfMat("../2wdata/H/"+filename,[x',DistH],"%6e")
fprintfMat("../2wdata/S/"+filename,[x',DistS],"%6e")
fprintfMat("../2wdata/C/"+filename,[x',DistC],"%6e")
fprintfMat("../2wdata/Des/SCH_N"+string(N)+"_Mts"+string(Mts)+".dat",[ds',dc',dh'],"%6e")

filename2 = "ProbEqN"+string(N)+"_Mts"+string(Mts)+".dat"
fprintfMat("../2wdata/H/"+filename2,[t',ProbEH,CoheH],"%6e")
fprintfMat("../2wdata/S/"+filename2,[t',ProbES,CoheS],"%6e")
fprintfMat("../2wdata/C/"+filename2,[t',ProbEC,CoheC],"%6e")


//exit




