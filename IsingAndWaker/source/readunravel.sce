
exec('../../QInfLib/WkFunct.sci',-2)
exec('../../QInfLib/LCFuct.sci',-2)


N = 18
tmap = "C"
fdir  = "..\..\unravel_ndm\data\PD\MI"+tmap+"20_"+string(N)+"_000000000111111111_18.000_10000_PD.dat"

wdir = "..\data\N"+string(N)+"\Pv_w1"+tmap+"_N"+string(N)+"_Mts60_000000000111111111.ou"

data = fscanfMat(fdir);

     
p= zeros(N+1,61);
p(:,1) = psutrace([0,0,1],1,N);
for k=1:60;
   c = allwalks(data(:,k),N);
   p(:,k+1) = psutrace(c,1,N);
end

fprintfMat(wdir,p,"%6e")
