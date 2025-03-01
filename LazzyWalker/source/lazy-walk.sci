// ===============================================
// Intento de extesion cuantica con caminate
// perezoso usando mapas globales
// ==============================================

exec("../../QInfLib/WkFunct.sci",-1)
exec("../../QInfLib/LCfuct.sci",-1)



N = 500;
t = N/2-1;
//Ncase = "H";
Nqb = 16;
pnm = (Nqb-1)/Nqb;//0.5 //  pnm \in [0.5:1]

//if Ncase ~= "C" then;
//   [k1,k2,k3] = KrausLWalk(N,pnm,Ncase);
//end
   [k1h,k2h,k3h] = KrausLWalk(N,pnm,"H");
   [k1s,k2s,k3s] = KrausLWalk(N,pnm,"S");
Rhoh = zeros(N,N);
Rhoh(N/2,N/2) = 1;
Rhos = zeros(N,N);
Rhos(N/2,N/2) = 1;

p = zeros(N,t+1);
p(:,1) = diag(Rhoh);

ph = zeros(N,t+1);
ph(:,1) = diag(Rhoh);

ps = zeros(N,t+1);
ps(:,1) = diag(Rhos);



for k = 2:t+1;

    Rhoh = k1h*Rhoh*k1h'+k2h*Rhoh*k2h'+ k3h*Rhoh*k3h';
    Rhos = k1s*Rhos*k1s'+k2s*Rhos*k2s'+ k3s*Rhos*k3s';
    ph(:,k)= diag(Rhoh);
    ps(:,k)= diag(Rhos);
    p(:,k) = PasoCwalk(p(:,k-1),0.5-pnm*0.5,0.5-pnm*0.5);

    if modulo((k-1),Nqb) == 0 then; 
        mprintf("pasos "+string((k-1)/Nqb)+" de "+string((t+1)/Nqb)+"\n")
    end
    
    // if Ncase == "C" then;
    //     p(:,k) = PasoCwalk(p(:,k-1),0.5-pnm*0.5,0.5-pnm*0.5)
    // else
    //     Rho = k1*Rho*k1'+k2*Rho*k2'+ k3*Rho*k3';
    //     p(:,k)= diag(Rho);
    // end

end

[x,m1,dh] = variancewalker(ph);
[x,m1,ds] = variancewalker(ps);
[x,m1,dc] = variancewalker(p);

filename = "ProbN"+string(N)+"_pnm"+string(pnm)+"_Nqb"+string(Nqb)+".dat"
fprintfMat("../data/H/"+filename,[x',ph],"%6e")
fprintfMat("../data/S/"+filename,[x',ps],"%6e")
fprintfMat("../data/C/"+filename,[x',p],"%6e")
fprintfMat("../data/Des/SCH_N"+string(N)+"_pnm"+string(pnm)+"_Nqb"+string(Nqb)+".dat",[ds',dc',dh'],"%6e")
