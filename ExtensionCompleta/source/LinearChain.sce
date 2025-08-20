// Copyright (C) 2017 - Corporation - Gustavo Montes
//
// About your license if you have any
//
// Date of creation: 10/02/2017
//
// ==================================
// Load quantum information libraries
// ==================================
//exec('quinf.sci',-1) 
clear
exec('../../QInfLib/LCFuct.sci',-2)
exec('../../QInfLib/Map3qb.sci',-2)


// ===  Use memory ===
//stacksize('max');

grand('setsd',int(getdate('s')));

// ==========================
//   Definition of parameters
// ==========================
Nqb   = 8;             // Numerode qbits
Ncase = 'C'     // "G" para usar theta
theta = 7*%pi/8
Mts   = 15;


dim   = 2^Nqb;          // Dimension del vec
nstep = Mts*Nqb;         // numero de pasos mc

//dir   = './p_0/Rho'; // directory to save the density matrix


// ==================================================================
// Mode selection:
// set 'ModeSelecat' to one of the following options
//    0   : initial congiguration with zero magnetization choosen
//          randomly 
//    1   : initial configuration defined in 'binaryState'
//
//    2   : maximal mixture  id / dim
//
//    3   :  mixture  of  all magnetic zero states
ModeSelect  = 3;
binaryState = '00001111';

// ===============================
//   Definition of some  variables
// ===============================
maxNumberStates = 1;


// =========================
//
so1 = swapOperation(Nqb, 1);
so2 = so1';
//so2 = swapOperation(Nqb, 2);



// arrays with the information of kind of step
kindstep = ones(Mts,1);
if Ncase == "C" then
    kindstep(:) = 0;
    Nc = "C"
    Ncase  = "H"
else
    Nc = "Ncase"
end
kindstep = kron(kindstep,ones(Nqb,1));

// vector with obs.  of all states
basisDomain = getDomainOfBasis(Nqb);
basisMagnetic = getMagneticMomentumOfBasis(Nqb);
basisHammin = getHamminDistOfBasis(Nqb);


//Em=min(HH);
//Ne=find(HH==Em);
// ==================================================================
// Modes configuration
// ==================================================================

if (ModeSelect==0) then
   infoState    = getInitialStates(Nqb, 1);
   initialState = infoState.matrix;
   filename     = '../data/N'+string(Nqb)+'/'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'_'+string(Nqb)+'.ou';
   filenameProbvec = '../data/N'+string(Nqb)+'/Prob'+Ncase+'_N'+string(Nqb)+'_Mts'+string(Mts)+'.ou';
elseif (ModeSelect==1) then
   initialState = bin2projector(binaryState, Nqb);
   filename     = '../data/N'+string(Nqb)+'/'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'_'+'.ou'; 
   filenameProbvec = '../data/N'+string(Nqb)+'/Prob'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+"_"+binaryState+'.ou';
elseif (ModeSelect==2) then
   maxMixture   = eye(dim, dim) / dim;
   initialState = maxMixture; 
   filename     = '../data/IS_maxMixture_'+string(Nqb)+string(qstep1)+'_'+string(qstep2)+'.ou';
else
   psi0 = ones(dim,1);
   psi0(basisMagnetic ~= 0) = 0;
   psi0 =  psi0/sum(psi0);
   initialState = diag(psi0); 
   //filename = './data/N'+string(Nqb)+'/'+Ncase+string(qstep1)+'_'+string(qstep2)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';
  if Nc == "C" then
    filename = '../data/N'+string(Nqb)+'/'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix.ou';
   //filenameProbvec = './data/N'+string(Nqb)+'/Prob'+Ncase+string(qstep1)+'_'+string(qstep2)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';
   filenameProbvec = '../data/N'+string(Nqb)+'/Prob'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix.ou';
   else
   filename = '../data/N'+string(Nqb)+'/'+Ncase+'7pi8_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix.ou';
   //filenameProbvec = './data/N'+string(Nqb)+'/Prob'+Ncase+string(qstep1)+'_'+string(qstep2)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';
   filenameProbvec = '../data/N'+string(Nqb)+'/Prob'+Ncase+'7pi8_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix.ou';
  end
end 

// ==================================================================
//                                           Here start the evolution
// ==================================================================
for j=1:maxNumberStates  

    // ==============================================================
    // Choose initial pure states with same magnetization 
    //	PromEmin=zeros(nstep,1);
    //
             Rho = initialState;
           trRho = zeros(nstep+1);
          domain = zeros(nstep+1);
          Purity = zeros(nstep+1);
       Coherence = zeros(nstep+1);
          ProbEq = zeros(nstep+1);
    magetization = zeros(nstep+1);
          Hammin = zeros(nstep+1);
         Probvec = zeros(dim,nstep+1); 

        trRho(1) = getTrace(Rho);
       domain(1) = getDomain(Rho, basisDomain);
       Purity(1) = getPurity(Rho);
    Coherence(1) = getCoherence(Rho);
       ProbEq(1) = abs(Rho(1,1))+abs(Rho(dim,dim));
magnetizacion(1) = getDomain(Rho,basisMagnetic);
       Hammin(1) = getDomain(Rho,basisHammin);
    // Energy(1) = diag(Rho)'*HH; 
    Probvec(:,1) = diag(Rho);
    // for icont=1:size(Ne,2);PromEmin(1)=PromEmin(1)+Rho(Ne(icont),Ne(icont));end

    //  state(1,:) = diag(Rho)' ;
	//saveDensityMatrix(Rho, dir, 1);

    for n = 2:nstep+1 // loop for time evolution nstep = Mts*nqbit
       tmps= 0;
   
       for idx = 1:Nqb  // loop for convex operation
  	  
           if kindstep(n-1) == 0 then;
               tmp = ClasicalStep(idx,so1,so2,Rho,Nqb,Ncase);
           else;
               tmp = QuantumStep(idx,so1,so2,Rho,Nqb,Ncase,theta);
           end

           tmps  = tmps + tmp;
       end // end convex operation
       Rho = tmps / Nqb;

       if(modulo((n-1),Nqb ))==0 then;
       //   Probvec(:,(n-1)/Nqb +1) = diag(Rho);
          mprintf("avance "+string((n-1)/Nqb/Mts)+"\n")
       end
       Probvec(:,n) = diag(Rho);
       //compute observables
       trRho(n)     = getTrace(Rho);
       domain(n)    = getDomain(Rho, basisDomain);
       Purity(n)    = getPurity(Rho);
       Coherence(n) = getCoherence(Rho);
       ProbEq(n)    = abs(Rho(1,1))+abs(Rho(dim,dim));
       magnetization(n) = getDomain(Rho,basisMagnetic);
       Hammin(n) = getDomain(Rho,basisHammin);
     end // end time evolution

// ===== save  =====
  // 
   unt = file('open', filename, 'unknown');
   write(unt,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt, [real(trRho), real(domain/Nqb), real(ProbEq),  real(magnetization), real(Hammin)  ,real(Purity), real(Coherence)], '(7f11.6)')
   file('close', unt)
   fprintfMat( filenameProbvec, real(Probvec), "%6e")

  disp("Final probability")
  disp(ProbEq(n))

//end

  disp("===================================================")
  disp(" DONE !!!")
end    //end loop for automatics generation
