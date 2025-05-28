
// Codigo para extensiones cuanticas evolucionando solo un caminante
// creado por la frontera  01 en estados dela forma
//
//                   000..0011...111
//
// solo queremos ver la distribución de prob de la frontera formada por
// 01
//
//
// ==================================
// Load quantum information libraries

exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)

function [Cohere,ProbEq,Distw1,Probww] = LocalTwoWalkers(N,kState,Ncase,Mts);

// ==========================
//   Definition of parameters
// ==========================
//     = 10;             // Numero de espacios 
//Ncase = 'H'            // "C" "H" "S"
//Mts   = 120 ;

//format("v",10)

ProbEq = zeros(N*Mts+1,1);
Cohere = zeros(N*Mts+1,1);
Probww = zeros(N^2,N*Mts+1);
Distw1 = zeros(N,N*Mts+1);

Id = eye(N,N);


if Ncase ~= "C" then;
    Rho = InitialState(Ncase,N,kState);//kbW(N/2,N,N/2,1,N);
    Probww(:,1) = diag(Rho);
    Distw1(:,1) = psutrace(vectokets(diag(Rho),N),1,1,N);
else
    Tw = TmatLazzyW((N-2)/N,1/N,N);
    T = TmatColision(N)*(kron(Tw,eye(N,N))+kron(eye(N,N),Tw))/2
    P = InitialState(Ncase,N,kState);   // condicion incicial1
    Probww(:,1) = P;
    Distw1(:,1) = psutrace(vectokets(P,N),1,1,N)
end

for k = 1:Mts;         // ciclo sobre mts     
    for j = 1:N;         // ciclo sobre pasos elementales
        cont = (k-1)*N + j;
	t = 0;

        if Ncase ~="C" then
            for idx = 1:N; // ciclo suma convexa
		K1 = Lkraus(idx,1,Ncase,N);
		K2 = Lkraus(idx,2,Ncase,N);
		//K = kron(K1,K2)*ProjecMov(idx,N);
		K = KProy(kron(K1,K2),idx,N);
		[isubsp] = find(diag(K) ~= 1);
		Rhotem = Rho;
		Rhotem(:,isubsp) =   Rhotem*K(isubsp,:)';
		Rhotem(isubsp,:) = K(isubsp,:)*Rhotem; 
		t = t + Rhotem ;
		// t = t + K*Rho*K';
		
            end   // fin ciclo sobre suma convexa
	    
	    Rho = (t/N);
 	    Probww(:,cont+1) = diag(Rho);
	    Distw1(:,cont+1) = psutrace(vectokets(diag(Rho),N),1,1,N)  
	    ProbEq(cont+1) = 1 - sum(Distw1(:,cont+1));
	    Cohere(cont+1) = sum(abs(Rho)) -1 +ProbEq(cont+1);	    
	else
            P = T*P;
	    Probww(:,cont+1) = P;
            Distw1(:,cont+1) = psutrace( vectokets(P,N),1,1,N);
            ProbEq(cont+1)   = 1-sum(Distw1(:,cont+1));
        end
    end   // fin ciclo sobre pasos elementales 

end   // fin ciclo sobre mts

end


for N = [14:2:18]//:26 30 40 ];
Mts = 120;
disp(N)
if N== 30 then; Mts =180; end
if N== 40 then; Mts =280; end
if N== 50 then; Mts =420; end
kState = 6;

kname = kStateName(kState);

// ======================================================
//  [Cohere,ProbEq,Distw1,Probww] = LocalTwoWalkers(N,Ncase,Mts);

[CoheC,ProbEC,DistC,ProbwwC] = LocalTwoWalkers(N,kState,"C",Mts); 
disp("Termino C")
[CoheS,ProbES,DistS,ProbwwS] = LocalTwoWalkers(N,kState,"S",Mts); 
disp("Termino S")
[CoheH,ProbEH,DistH,ProbwwH] = LocalTwoWalkers(N,kState,"H",Mts); 
disp("Termino H")

[x,m1,dh] = variancewalker(DistH);
[x,m1,dc] = variancewalker(DistC);
[x,m1,ds] = variancewalker(DistS);


// ======================================================
// save


filename = "ProbN"+string(N)+"_Mts"+string(Mts)+kname+".dat"
fprintfMat("../Local2wdata/H/"+filename,[x',DistH],"%6e")
fprintfMat("../Local2wdata/S/"+filename,[x',DistS],"%6e")
fprintfMat("../Local2wdata/C/"+filename,[x',DistC],"%6e")
fprintfMat("../Local2wdata/Des/SCH_N"+string(N)+"_Mts"+string(Mts)+kname+".dat",[ds',dc',dh'],"%6e")

t = [0:N*Mts]/N;

filename2 = "ProbEqN"+string(N)+"_Mts"+string(Mts)+kname+".dat"
fprintfMat("../Local2wdata/H/"+filename2,[t',ProbEH,CoheH],"%6e")
fprintfMat("../Local2wdata/S/"+filename2,[t',ProbES,CoheS],"%6e")
fprintfMat("../Local2wdata/C/"+filename2,[t',ProbEC,CoheC],"%6e")


[pos1,pos2] = TwowalkersIndex(N);

filename3 = "ProbWWN"+string(N)+"_Mts"+string(Mts)+kname+".dat"
fprintfMat("../Local2wdata/H/"+filename3,[pos1,pos2,ProbwwH],"%6e")
fprintfMat("../Local2wdata/S/"+filename3,[pos1,pos2,ProbwwS],"%6e")
fprintfMat("../Local2wdata/C/"+filename3,[pos1,pos2,ProbwwC],"%6e")

end
