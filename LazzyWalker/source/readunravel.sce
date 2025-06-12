
exec('../../QInfLib/WkFunct.sci',-2)
exec('../../QInfLib/LCFuct.sci',-2)


N = 16
tmap = "C"
//fdir  = "..\..\unravel_ndm\data\PD\MI"+tmap+"20_"+string(N)+"_000000000111111111_18.000_10000_PD.dat"
fdir = "../../unravel_ndm/data/PD/MIH00_"+string(N)+"_0.000_40k_PD.dat"


//wdir = "..\data\N"+string(N)+"\Pv_w1"+tmap+"_N"+string(N)+"_Mts60_00000001111111.ou"

data = fscanfMat(fdir);

dom = getDomainOfBasis(N);
indx= find(dom==2);

pos = [N/2+1:N,1:N/2];
dis= [0:N/2]

distP = zeros(N/2+1,60);
p= zeros(N+1,60);

//p(:,1) = psutrace([0,0,1],1,-N/2,N/2);
for k=1:60;
   c = allwalks2dom(indx,data(2:N^2-N+1,k),N);
   for j=1:size(c,1);
      probww(c(j,1)+N/2,modulo(c(j,2)+N-1,N)+1) = c(j,3);
   end;
   for j =0:N-1
      if j> N/2 then; jj=N-j;  else; jj=j;end
      distP(jj+1,k) = distP(jj+1,k) +  sum(diag(probww +probww',j));
   end
   if k==10 then ;  pause end;
   p(:,k) =   psutrace(c,1,-N/2,N/2);

end

//fprintfMat(wdir,p,"%6e")
