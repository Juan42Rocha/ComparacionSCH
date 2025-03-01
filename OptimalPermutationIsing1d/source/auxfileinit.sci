	   CtrRho = zeros(Mts+1,1);
          Cdomain = zeros(Mts+1,1);
	  CPurity = zeros(Mts+1,1);
       CCoherence = zeros(Mts+1,1);
          CProbEq = zeros(Mts+1,1);
   Cmagnetization = zeros(Mts+1,1);
          CHammin = zeros(Mts+1,1);
         CProbvec = zeros(dim,Mts+1);


	   trRho1 = zeros(Mts+1,1);
          domain1 = zeros(Mts+1,1);
	  Purity1 = zeros(Mts+1,1);
       Coherence1 = zeros(Mts+1,1);
          ProbEq1 = zeros(Mts+1,1);
   magnetization1 = zeros(Mts+1,1);
          Hammin1 = zeros(Mts+1,1);

	   trRho2 = zeros(Mts+1,1);
          domain2 = zeros(Mts+1,1);
	  Purity2 = zeros(Mts+1,1);
       Coherence2 = zeros(Mts+1,1);
          ProbEq2 = zeros(Mts+1,1);
   magnetization2 = zeros(Mts+1,1);
          Hammin2 = zeros(Mts+1,1);

   //         trRho3 = zeros(Mts+1,1);
   //        domain3 = zeros(Mts+1,1);
   // 	  Purity3 = zeros(Mts+1,1);
   //     Coherence3 = zeros(Mts+1,1);
   //        ProbEq3 = zeros(Mts+1,1);
   // magnetization3 = zeros(Mts+1,1);
   //        Hammin3 = zeros(Mts+1,1);

        CtrRho(1) = getTrace(CRho);
       Cdomain(1) = getDomain(CRho, basisDomain);
       CPurity(1) = getPurity(CRho);
    CCoherence(1) = getCoherence(CRho);
       CProbEq(1) = abs(CRho(1,1))+abs(CRho(dim,dim));
Cmagnetizacion(1) = getDomain(CRho,basisMagnetic);
       CHammin(1) = getDomain(CRho,basisHammin);
 
    
        trRho1(1) = getTrace(Rho1);
       domain1(1) = getDomain(Rho1, basisDomain);
       Purity1(1) = getPurity(Rho1);
    Coherence1(1) = getCoherence(Rho1);
       ProbEq1(1) = abs(Rho1(1,1))+abs(Rho1(dim,dim));
magnetizacion1(1) = getDomain(Rho1,basisMagnetic);
       Hammin1(1) = getDomain(Rho1,basisHammin);

        trRho2(1) = getTrace(Rho2);
       domain2(1) = getDomain(Rho2, basisDomain);
       Purity2(1) = getPurity(Rho2);
    Coherence2(1) = getCoherence(Rho2);
       ProbEq2(1) = abs(Rho2(1,1))+abs(Rho2(dim,dim));
magnetizacion2(1) = getDomain(Rho2,basisMagnetic);
       Hammin2(1) = getDomain(Rho2,basisHammin);

        trRho3(1) = getTrace(Rho3);
       domain3(1) = getDomain(Rho3, basisDomain);
       Purity3(1) = getPurity(Rho3);
    Coherence3(1) = getCoherence(Rho3);
       ProbEq3(1) = abs(Rho3(1,1))+abs(Rho3(dim,dim));
magnetizacion3(1) = getDomain(Rho3,basisMagnetic);
       Hammin3(1) = getDomkain(Rho3,basisHammin);


