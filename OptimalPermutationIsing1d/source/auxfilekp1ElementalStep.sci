        CtrRho(k+1) = getTrace(CRho);
       Cdomain(k+1) = getDomain(CRho, basisDomain);
       CPurity(k+1) = getPurity(CRho);
    CCoherence(k+1) = getCoherence(CRho);
       CProbEq(k+1) = abs(CRho(1,1))+abs(CRho(dim,dim));
Cmagnetization(k+1) = getDomain(CRho,basisMagnetic);
       CHammin(k+1) = getDomain(CRho,basisHammin);
 
 
        trRho1(k+1) = getTrace(Rho1);
       domain1(k+1) = getDomain(Rho1, basisDomain);
       Purity1(k+1) = getPurity(Rho1);
    Coherence1(k+1) = getCoherence(Rho1);
       ProbEq1(k+1) = abs(Rho1(1,1))+abs(Rho1(dim,dim));
magnetization1(k+1) = getDomain(Rho1,basisMagnetic);
       Hammin1(k+1) = getDomain(Rho1,basisHammin);

        trRho2(k+1) = getTrace(Rho2);
       domain2(k+1) = getDomain(Rho2, basisDomain);
       Purity2(k+1) = getPurity(Rho2);
    Coherence2(k+1) = getCoherence(Rho2);
       ProbEq2(k+1) = abs(Rho2(1,1))+abs(Rho2(dim,dim));
magnetization2(k+1) = getDomain(Rho2,basisMagnetic);
       Hammin2(k+1) = getDomain(Rho2,basisHammin);

        trRho3(k+1) = getTrace(Rho3);
       domain3(k+1) = getDomain(Rho3, basisDomain);
       Purity3(k+1) = getPurity(Rho3);
    Coherence3(k+1) = getCoherence(Rho3);
       ProbEq3(k+1) = abs(Rho3(1,1))+abs(Rho3(dim,dim));
magnetization3(k+1) = getDomain(Rho3,basisMagnetic);
       Hammin3(k+1) = getDomain(Rho3,basisHammin);
