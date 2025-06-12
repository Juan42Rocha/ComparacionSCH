
// Codigo para extensiones cuanticas evolucionando solo un caminante
// creado por la frontera  01 en estados dela forma
//
//                   000..0011...111
//
// solo queremos ver la distribución de prob de la frontera formada por
// 01
//
// en este archivo voy a intentar cambiar los dos caminantes
// por solo un caminante y una sola casilla donde hay aniquilacion 
// ==================================
// Load quantum information libraries
// AQUI SE INTENTO SIMPLICAR EL MODELO A UNO 1D, CON OPERADORES GLOBALES
// Y OPERACIONES LOCALES, NO ME FUE POSIBE RECREAR LAS EXTENSIONES
// DE GLAUBER
exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)

function [Cohere,ProbEq,Distw1,Probww] = LocalOneWalker(N,kState,Ncase,Mts);

// ==========================
//   Definition of parameters
// ==========================
//     = 10;             // Numero de espacios 
//Ncase = 'H'            // "C" "H" "S"
//Mts   = 120 ;

//format("v",10)

ProbEq = zeros(N*Mts+1,1);
Cohere = zeros(N*Mts+1,1);
Probww = zeros(N,N*Mts+1);
Distw1 = zeros(N,N*Mts+1);

Id = eye(N,N);

if Ncase ~= "C" then;
    Rho = diag(ketW(N/2,N))  ; //InitialState(Ncase,N,kState);
    Probww(:,1) = diag(Rho);
  //  Distw1(:,1) = psutrace(vectokets(diag(Rho),N),1,1,N);
else
    T = TmatLazzyW((N-2)/N,1/(N))
    T(1,:) = 0;
    P = ketW(N/2+1,N);//InitialState(Ncase,N,kState);   // condicion incicial1
    Probww(:,1) = P;
  //  Distw1(:,1) = psutrace(vectokets(P,N),1,1,N)
end

for k = 1:Mts;         // ciclo sobre mts     
    for j = 1:N;         // ciclo sobre pasos elementales
        cont = (k-1)*N + j;
	t = 0; 
        if Ncase ~="C" then
            for idx = 1:N; // ciclo suma convexa
		K1 = Lkraus(idx,1,Ncase,N);
		//[isubsp] = find(diag(K1) ~= 1);
		//Rhotem = Rho;
		//Rhotem(:,isubsp) =   Rhotem*K1(isubsp,:)';
		//Rhotem(isubsp,:) = K1(isubsp,:)*Rhotem;
		//Rhotem(:,1) = 0;
		//Rhotem(1,:) = 0;
		//t = t + Rhotem;
	        t = t + K1*Rho*K1';
            end   // fin ciclo sobre suma convexa
	 
	    //Rho = k1*Rho*k1'+k2*Rho*k2'+k3*Rho*k3'  ;
	    Rho = (t/N);
	    //Rho(:,1) = 0;
	    //Rho(1,:) = 0;
	    Probww(:,cont+1) = diag(Rho); 
	    ProbEq(cont+1) = 1 - sum(diag(Rho));
	    Cohere(cont+1) = sum(abs(Rho)) -1 +ProbEq(cont+1);	pause  
	else
            P = T*P;
	    Probww(:,cont+1) = P;
            ProbEq(cont+1)   = 1-sum(P);
        end
    end   // fin ciclo sobre pasos elementales 

end   // fin ciclo sobre mts

end


for N = [8];
Mts = 120;

if N== 30 then; Mts =180; end
if N== 40 then; Mts =280; end
if N== 50 then; Mts =420; end
kState = 5;

kname =""; //kStateName(kState);

// ======================================================
//  [Cohere,ProbEq,Distw1,Probww] = LocalTwoWalkers(N,Ncase,Mts);

[CoheC,ProbEC,DistC,ProbwwC] = LocalOneWalker(N,kState,"C",Mts); 
disp("Termino C")
[CoheS,ProbES,DistS,ProbwwS] = LocalOneWalker(N,kState,"S",Mts); 
disp("Termino S")
[CoheH,ProbEH,DistH,ProbwwH] = LocalOneWalker(N,kState,"H",Mts); 
disp("Termino H")

[x,m1,dh] = variancewalker(DistH);
[x,m1,dc] = variancewalker(DistC);
[x,m1,ds] = variancewalker(DistS);


// ======================================================
// save


filename = "ProbN"+string(N)+"_Mts"+string(Mts)+kname+".dat"
fprintfMat("../Local1wdata/H/"+filename,[x',DistH],"%6e")
fprintfMat("../Local1wdata/S/"+filename,[x',DistS],"%6e")
fprintfMat("../Local1wdata/C/"+filename,[x',DistC],"%6e")
fprintfMat("../Local1wdata/Des/SCH_N"+string(N)+"_Mts"+string(Mts)+kname+".dat",[ds',dc',dh'],"%6e")

t = [0:N*Mts]/N;

filename2 = "ProbEqN"+string(N)+"_Mts"+string(Mts)+kname+".dat"
fprintfMat("../Local1wdata/H/"+filename2,[t',ProbEH,CoheH],"%6e")
fprintfMat("../Local1wdata/S/"+filename2,[t',ProbES,CoheS],"%6e")
fprintfMat("../Local1wdata/C/"+filename2,[t',ProbEC,CoheC],"%6e")


// [pos1,pos2] = TwowalkersIndex(N);

// filename3 = "ProbWWN"+string(N)+"_Mts"+string(Mts)+kname+".dat"
// fprintfMat("../Local1wdata/H/"+filename3,[pos1,pos2,ProbwwH],"%6e")
// fprintfMat("../Local1wdata/S/"+filename3,[pos1,pos2,ProbwwS],"%6e")
// fprintfMat("../Local1wdata/C/"+filename3,[pos1,pos2,ProbwwC],"%6e")

end
