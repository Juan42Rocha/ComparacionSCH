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
exec('../../QInfLib/WkFunct.sci',-2)
exec('../../QInfLib/Map3qb.sci',-2)



// ===  Use memory ===	
//stacksize('max');

grand('setsd',int(getdate('s')));

// ==========================
//   Definition of parameters
// ==========================
Nqb   = 10;             // Numerode qbits
Ncase = 'H'
Mts   = 1 ;

dim   = 2^Nqb;          // Dimension del vec
nstep = Mts*Nqb;         // numero de pasos mc


//dir   = './p_0/Rho'; // directory to save the density matrix

ModeSelect  = 1;
binaryState = '0000011111';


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

// ===============================
//   Definition of some  variables
// ===============================
maxNumberStates = 1;



kindstep = ones(nstep,1);  
if Ncase == "C" then
    Nc = "C";
    Ncase = "H";
    kindstep(:) = 0;
else
    Nc = Ncase;
end


// =========================
//
so1 = swapOperation(Nqb, 1);
so2 = so1';
//so2 = swapOperation(Nqb, 2);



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
   filename     = '../data/N'+string(Nqb)+'/'+Nc+"N"+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
elseif (ModeSelect==1) then
   initialState = bin2projector(binaryState, Nqb);
   filename     = '../data/N'+string(Nqb)+'/'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
   filenameProbvec = '../data/N'+string(Nqb)+'/Pv_I'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
   filenameProbw1  = '../data/N'+string(Nqb)+'/Pv_w1'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
  //// filenameProbvec = '../data/N'+string(Nqb)+'/ProbVec_walkers'+Nc+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'mat';
//   filename     = '../data/N'+string(Nqb)+'/'+'C_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
//   filenameProbvec = '../data/N'+string(Nqb)+'/Pv_I'+'C_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
//   filenameProbw1  = '../data/N'+string(Nqb)+'/Pv_w1'+'C_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'.ou';
elseif (ModeSelect==2) then
   maxMixture   = eye(dim, dim) / dim;
   initialState = maxMixture; 
   filename     = './data/IS_maxMixture_'+string(Nqb)+'.ou';
else
   psi0 = ones(dim,1);
   psi0(basisMagnetic ~= 0) = 0;
   psi0 =  psi0/sum(psi0);
   initialState = diag(psi0); 
   filename = './data/N'+string(Nqb)+'/'+Nc+string(qstep1)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';
   filenameProbvec = './data/N'+string(Nqb)+'/ProbVec_walkers'+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';

end 

// ==================================================================
//                                           Here start the evolution
// ==================================================================
for j=1:maxNumberStates  

    // ==============================================================
    // Choose initial pure states with same magnetization 
    //	PromEmin=zeros(nstep,1);
    //
             Rho =  initialState;
	     Rho(32,16) =  1;
	   trRho = zeros(nstep+1);
          domain = zeros(nstep+1);
	  Purity = zeros(nstep+1);
       Coherence = zeros(nstep+1);
          ProbEq = zeros(nstep+1);
    magetization = zeros(nstep+1);
          Hammin = zeros(nstep+1);
         walkers = list();//zeros(Nqb,nstep+1);
         Probvec = zeros(dim,nstep+1); 
        Probwalk = zeros(Nqb+1,nstep+1);
	
        trRho(1) = getTrace(Rho);
       domain(1) = getDomain(Rho, basisDomain);
       Purity(1) = getPurity(Rho);
    Coherence(1) = getCoherence(Rho);
       ProbEq(1) = abs(Rho(1,1))+abs(Rho(dim,dim));
magnetizacion(1) = getDomain(Rho,basisMagnetic);
       Hammin(1) = getDomain(Rho,basisHammin);
    walkers($+1) = allwalks(diag(Rho),Nqb);
   Probwalk(:,1) = psutrace(walkers(1),1,-Nqb/2,Nqb/2);
    // Energy(1) = diag(Rho)'*HH; 
  Probvec(:,1) = diag(Rho);
  
    // for icont=1:size(Ne,2);PromEmin(1)=PromEmin(1)+Rho(Ne(icont),Ne(icont));end

    //  state(1,:) = diag(Rho)' ;
	//saveDensityMatrix(Rho, dir, 1);

    for n = 2:nstep+1 // loop for time evolution nstep = Mts*nqbit
       tmps= 0;
   
       for idx = 1:Nqb  // loop for convex operation
  	  pause
           if kindstep(n-1) == 0 then;
               tmp = ClasicalStep(idx,so1,so2,Rho,Nqb,Ncase);
           else;
               tmp = QuantumStep(idx,so1,so2,Rho,Nqb,Ncase);
           end
           
           tmps  = tmps + tmp;
       end // end convex operation
       Rho = tmps / Nqb;
           

       //compute observables
       trRho(n)     = getTrace(Rho);
       domain(n)    = getDomain(Rho, basisDomain);
       Purity(n)    = getPurity(Rho);
       Coherence(n) = getCoherence(Rho);
       ProbEq(n)    = abs(Rho(1,1))+abs(Rho(dim,dim));
       magnetization(n) = getDomain(Rho,basisMagnetic);
       Hammin(n) = getDomain(Rho,basisHammin);
       Probvec(:,n) = diag(Rho);
       walkers($+1) = allwalks(diag(Rho),Nqb);
       Probwalk(:,n) = psutrace(walkers(n),1,-Nqb/2,Nqb/2);
       pause

       if(modulo((n-1),Nqb ))==0 then;
   //       Probvec(:,(n-1)/Nqb +1) = diag(Rho);
          mprintf("avance "+string((n-1)/Nqb/Mts)+"\n")
          pause
       end

     end // end time evolution
pause
// ===== save  =====
  // 
   unt = file('open', filename, 'unknown');
   write(unt,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt, [trRho, domain/Nqb, ProbEq,  magnetization, Hammin  ,Purity, Coherence], '(7f11.6)')
   file('close', unt)

//   untI = file('open', filenameProbvec, 'unknown');
//   write(untI,'# diag(Rho_(t=k)) {k=0, ... ,Mts*N} ')
//   write(untI, [Probvec], '('+string(nstep+1)+'f11.6)')
//   fi1e('close', untI)
   
   // untw = file('open', filenameProbw1, 'unknown');
   // write(untw,'# diag( tr_{2} Rhowalks(t=k)  ) {k=0, ..., Mts*N} primer entrada prob. equi ')
   // write(untw, [Probwalk], '('+string(nstep+1)+'f11.6)')
   // file('close', untw)
  // unt2 = mopen( filenameProbw1,"wt");
   fprintfMat(filenameProbw1, Probwalk, "%.4e")
  // mclose("all")

 //  unt2 = file('open', filenameProbvec, 'unknown');
 //  write(unt2,'#   Prob vectors by mts ')
 //  write(unt2, Probvec, '('+string(Mts+1) +'f11.6)')
 //  file('close', unt2)
  
 
// savematfile(filenameProbvec,"walkers","Probvec")
//  disp("Final probability")
//  disp(ProbEq(n))


//end

  disp("===================================================")
  disp(" DONE !!!")
end    //end loop for automatics generation
