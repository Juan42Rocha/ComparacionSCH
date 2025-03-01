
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
exec('../../QInfLib/MkFunct.sci',-1)

function Walkerevol(N,Ncase,Mts);
// ===  Use memory ===
//stacksize('max');

grand('setsd',int(getdate('s')));

// ==========================
//   Definition of parameters
// ==========================
//N     = 10;             // Numero de espacios 
//Ncase = 'S'            // "C" "H" "S"
//Mts   = 1 ;

//format("v",10)
folder  = "..\data\w1\"

Prob = zeros(N,N*Mts+1);
Prob(N/2,1) = 1;

if Ncase ~= "C" then;
    Rho = diag(Prob(:,1));
end


for k = 1:Mts;         // ciclo sobre mts     
    for j = 1:N;         // ciclo sobre pasos elementales
        cont = (k-1)*N + j;
	t = 0;
        for idx = 2:N-1; // ciclo suma convexa
            if Ncase=="C" then;
   	        [L,R]  = Cwalkstep(N,idx);
	    	t = t + (L+R)*Prob(:,cont)/2;
	    else
		[L,R] = Qwalkstep(N,idx,Ncase);
	    	t = t + R*Rho*R';
	    end
        end   // fin ciclo sobre suma convexa
	
    	if Ncase == "C" then
            Prob(:,cont+1) = (t + 2*Prob(:,cont))/N;
	else
	    Rho = (t + 2*Rho)/N;
	    Prob(:,cont+1) = diag(Rho);
	end
    end   // fin ciclo sobre pasos elementales 

end   // fin ciclo sobre mts


filename= [folder+ "Pv_w1"+Ncase+"_N"+string(N)+"_t"+string(cont+1)+".dat"];
fig = mopen(filename,"wt");	
fprintfMat(filename,Prob,"%.6e" ); //,"%.3e" )
mclose(fig);


end