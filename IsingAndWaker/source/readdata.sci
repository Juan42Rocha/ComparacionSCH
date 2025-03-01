//
// función para la primera interpolación
//
function read1();
Nqb = 8;
Ncase = "H"
Mts = 30;

//H10_N10_Mts20mag0mixv3.ou
    domH = 0;
for  k=1:30;
    data =   fscanfMat("..\data\N"+str(Nqb)+"\"+Ncase+str(k)+"_N"+str(Nqb)+"_Mts30mag0mixv3.ou");
    domH = domH +  data(:,:);
end

data =   fscanfMat("..\data\N"+string(Nqb)+"\"+Ncase+string(k+1)+"_N"+string(Nqb)+"_Mts30mag0mixv3.ou");
domH = domH -  (k-1)*data(:,:);


Ncase = "S"
    domS = 0;
for  k=1:30;
    data =   fscanfMat("..\data\N"+string(Nqb)+"\"+Ncase+string(k)+"_N"+string(Nqb)+"_Mts30mag0mixv3.ou");
    domS = domS +  data(:,:);
end

//Ncase = "H"

data =   fscanfMat("..\data\N"+string(Nqb)+"\"+Ncase+string(k+1)+"_N"+string(Nqb)+"_Mts30mag0mixv3.ou");
domS = domS -  (k-1)*data(:,:);



   unt = file('open', '..\data/N'+str(Nqb)+'/'+'S1_N'+str(Nqb)+'_Mts'+str(Mts)+'mag0Completev3.ou', 'unknown')
   write(unt,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt, domS, '(7f11.6)')
   file('close', unt)


   unt = file('open', '..\data/N'+string(Nqb)+'/'+'H1_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0Completev3.ou', 'unknown')
   write(unt,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt, domH, '(7f11.6)')
   file('close', unt)

end


//
// Funcion para genetar la segunda perturbación
//

function read2(Nqb,Mts,Ncase);


//Nqb = 8;
//Mts = 30;
//Ncase = "H"

//H1_2_N10_Mts20mag0mixv3.ou
//H10_N10_Mts20mag0mixv3.ou
    domH = 0;
for  k=1:Mts-1;
for  j=k+1:Mts
    data =   fscanfMat("data\N"+str(Nqb)+"\"+Ncase+str(k)+"_"+str(j)+"_N"+str(Nqb)+"_Mts"+str(Mts)+"mag0mixv3.ou");
    domH = domH +  data(:,:);
end
end

// más (N-1)(N-2)/2 pasos clasicos 
data =   fscanfMat("data\N"+str(Nqb)+"\"+Ncase+string(Mts+1)+"_N"+string(Nqb)+"_Mts"+str(Mts)+"mag0mixv3.ou");
domH = domH + (Mts-1)*(Mts-2)*0.5*data(:,:);

// menos 1-perturbacion
for  k=1:Mts;
    data =   fscanfMat("data\N"+str(Nqb)+"\"+Ncase+str(k)+"_N"+str(Nqb)+"_Mts"+str(Mts)+"mag0mixv3.ou");
    domH = domH -(Mts-2)*data(:,:);
end
pause
 unt = file('open','./data/N'+str(Nqb)+'/'+Ncase+'_N'+str(Nqb)+'_Mts'+str(Mts)+'mag0P2Completev3.ou', 'unknown')
   write(unt,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt, domH, '(7f11.6)')
   file('close', unt)


end





function s= str(N)
    s = string(N);
end
