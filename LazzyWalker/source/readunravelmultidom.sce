
exec('../../QInfLib/WkFunct.sci',-2)
exec('../../QInfLib/LCFuct.sci',-2)


N = 20


tmap = "C"
fdir = "../../unravel_ndm/data/PD/MIC00_"+string(N)+"_"+string(N)+".000_40k_PD.dat"
wdir = "..\fromIsingdata\"+tmap+"\ProbMultDom_N"+string(N)+".dat"

data = fscanfMat(fdir);

tn = size(data,2);
t= [1:tn];
prob= zeros(tn,3);

//p(:,1) = psutrace([0,0,1],1,-N/2,N/2);
for k=1:tn;
   prob(k,2) = sum(data(2:N^2-N+1,k));
   prob(k,3) = sum(data([1,$],k));
   prob(k,1) =  1-sum(prob(k,[2:3]));
end

fprintfMat(wdir,[t' prob],"%6e")


tmap = "S"
fdir = "../../unravel_ndm/data/PD/MIS00_"+string(N)+"_0.000_40k_PD.dat"
wdir = "..\fromIsingdata\"+tmap+"\ProbMultDom_N"+string(N)+".dat"

data = fscanfMat(fdir);

tn = size(data,2);
t= [1:tn];
prob= zeros(tn,3);

//p(:,1) = psutrace([0,0,1],1,-N/2,N/2);
for k=1:tn;
   prob(k,2) = sum(data(2:N^2-N+1,k));
   prob(k,3) = sum(data([1,$],k));
   prob(k,1) =  1-sum(prob(k,[2:3]));
end

fprintfMat(wdir,[t' prob],"%6e")




tmap = "H"
fdir = "../../unravel_ndm/data/PD/MIH00_"+string(N)+"_0.000_40k_PD.dat"
wdir = "..\fromIsingdata\"+tmap+"\ProbMultDom_N"+string(N)+".dat"

data = fscanfMat(fdir);

tn = size(data,2);
t= [1:tn];
prob= zeros(tn,3);

//p(:,1) = psutrace([0,0,1],1,-N/2,N/2);
for k=1:tn;
   prob(k,2) = sum(data(2:N^2-N+1,k));
   prob(k,3) = sum(data([1,$],k));
   prob(k,1) =  1-sum(prob(k,[2:3]));
end

fprintfMat(wdir,[t' prob],"%6e")
