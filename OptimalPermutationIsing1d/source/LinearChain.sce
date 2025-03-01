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
Nqb   = 8;             // Numero de qbits
Ncase = 'S'
Mts   = 2;


dim   = 2^Nqb;          // Dimension del vec
nstep = Mts*Nqb;         // numero de pasos mc
qstep1 = 1;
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
binaryState = '0000011111';

// ===============================
//   Definition of some  variables
// ===============================
maxNumberStates = 1;


// =========================
//
so1 = swapOperation(Nqb, 1);
so2 = so1';
//so2 = swapOperation(Nqb, 2);


// vector with obs.  of all states
basisDomain = getDomainOfBasis(Nqb);
basisMagnetic = getMagneticMomentumOfBasis(Nqb);
basisHammin = getHamminDistOfBasis(Nqb);


// ==================================================================
// Modes configuration
// ==================================================================

if (ModeSelect==0) then
   infoState    = getInitialStates(Nqb, 1);
   initialState = infoState.matrix;
   filename     = './data/N'+string(Nqb)+'/'+Ncase+'_N'+string(qstep1)+'_'+string(qstep2)+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'_'+string(Nqb)+'.ou';
elseif (ModeSelect==1) then
   initialState = bin2projector(binaryState, Nqb);
   filename     = './data/N'+string(Nqb)+'/'+Ncase+string(qstep1)+'_'+string(qstep2)+string(qstep)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'_'+binaryState+'_'+string(Nqb)+'v3.ou';
 //   filename='./data/prueba.dat';
elseif (ModeSelect==2) then
   maxMixture   = eye(dim, dim) / dim;
   initialState = maxMixture; 
   filename     = './data/IS_maxMixture_'+string(Nqb)+string(qstep1)+'_'+string(qstep2)+'.ou';
else
   psi0 = ones(dim,1);
   psi0(basisMagnetic ~= 0) = 0;
   psi0 =  psi0/sum(psi0);
   initialState = diag(psi0);
   
   Cfilename = '../data/N'+string(Nqb)+'/C_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix3.ou';
   filename1 = '../data/N'+string(Nqb)+'/O1'+Ncase+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix3.ou';
   filename2 = '../data/N'+string(Nqb)+'/O2'+Ncase+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix3.ou';
   filename3 = '../data/N'+string(Nqb)+'/O3'+Ncase+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mix3.ou';
   //filenameProbvec = './data/N'+string(Nqb)+'/Prob'+Ncase+string(qstep1)+'_'+string(qstep2)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';
   filenameProbvec = './data/N'+string(Nqb)+'/Prob'+Ncase+string(qstep1)+'_N'+string(Nqb)+'_Mts'+string(Mts)+'mag0mixv3.ou';

end 

// ==================================================================
//                                           Here start the evolution
// ==================================================================

//for j=1:maxNumberStates  

    // ==============================================================
    // Choose initial pure states with same magnetization 
    //	PromEmin=zeros(nstep,1);
    //
             Rho1 = initialState;
             Rho2 = initialState;
	     Rho3 = initialState;
	     CRho = initialState;
	       
      exec("auxfileinit.sci",-1)


    //  state(1,:) = diag(Rho)' ;
	//saveDensityMatrix(Rho, dir, 1);

    for k = 1:Mts;     // loop for number of  montecarlo steps
        for j = 1:Nqb; // loop for one  montecarlo step	 

            if j ==1 then;
	        t0  = CRho;  // paso clasico a 0
	        tq0 = CRho;  // paso cuantico a 0
                t1  = Rho1;  // paso clasico a 1
	        tq1 = Rho1;  // paso cuantico a 1
	        t2  = Rho2;  // paso clasico a 2
		tq2 = Rho2;  // q a 2
		t3  = Rho3;  // c a 2
 	    end

            ctmp0 = 0;   // paso clasico a 0
	    qtmp0 = 0;   // paso cuantico a 0
	    ctmp1 = 0;   // paso clasico a 1
	    qtmp1 = 0;   // paso cuantico a 1
	    ctmp2 = 0;   // paso clasico a 2
	    qtmp2 = 0;   // paso cuantico a 2
	    ctmp3 = 0;   // paso clasico a 2
      
	    for idx  = 1:Nqb;  // loop for convex operation
                ctmp0  = ctmp0 + diag(CStep(idx,so1,so2,diag(t0),Nqb)); // c a 0
                qtmp0  = qtmp0 + QuantumStep(idx,so1,so2,tq0,Nqb,Ncase); // q a 0
	        ctmp1  = ctmp1 + diag(CStep(idx,so1,so2,diag(t1),Nqb)); // c a 1
                qtmp1  = qtmp1 + QuantumStep(idx,so1,so2,tq1,Nqb,Ncase); // q a 1
	        ctmp2  = ctmp2 + diag(CStep(idx,so1,so2,diag(t2),Nqb)); // c a 2
                qtmp2  = qtmp2 + QuantumStep(idx,so1,so2,tq2,Nqb,Ncase); // q a 2
	        ctmp3  = ctmp3 + diag(CStep(idx,so1,so2,diag(t3),Nqb)); // c a 3
            end // loop for convex operaton
	    t0  = ctmp0 ./Nqb;
	    tq0 = qtmp0 ./Nqb;
	    t1  = ctmp1 ./Nqb;
	    tq1 = qtmp1 ./Nqb;
	    t2  = ctmp2 ./Nqb;
	    tq2 = qtmp2 ./Nqb;
	    t3  = ctmp3 ./Nqb;
         end // loop for one montecarlo step

         CRho = t0 ;
         Rho1 = t1+tq0-t0 ;
         Rho2 = t2+tq1-t1;
         Rho3 = t3+tq2-t2;

         exec("auxfilekp1.sci",-1)      
 
         mprintf("avance "+string((k-1)/Mts)+"\n")

    end  // loop for montecarlos steps


    

// ===== save  =====
   
   Cunt = file('open', Cfilename, 'unknown');
   write(Cunt,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(Cunt, [CtrRho, Cdomain/Nqb, CProbEq,  Cmagnetization, CHammin  ,CPurity, CCoherence], '(7f11.6)')
   file('close', Cunt)


  unt1 = file('open', filename1, 'unknown');
   write(unt1,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt1, [trRho1, domain1/Nqb, ProbEq1,  magnetization1, Hammin1  ,Purity1, Coherence1], '(7f11.6)')
   file('close', unt1)

  unt2 = file('open', filename2, 'unknown');
   write(unt2,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
   write(unt2, [trRho2, domain2/Nqb, ProbEq2,  magnetization2, Hammin2  ,Purity2, Coherence2], '(7f11.6)')
   file('close', unt2)

 unt3 = file('open', filename3, 'unknown');
  write(unt3,'#  TrRho   Dom   Prob.Equil.  Magnetization   Hammindistance   purity    coherence ')
  write(unt3, [trRho3, domain3/Nqb, ProbEq3,  magnetization3, Hammin3  ,Purity3, Coherence3], '(7f11.6)')
  file('close', unt3)

  // unt2 = file('open', filenameProbvec, 'unknown');
  // write(unt2,'#   Prob vectors by mts ')
  // write(unt2, Probvec, '('+string(Mts+1) +'f11.6)')
  // file('close', unt2)

  disp("Final probability")
  disp(CProbEq(k))


//  end // end loop for realization
//end

  disp("===================================================")
  disp(" DONE !!!")

exit