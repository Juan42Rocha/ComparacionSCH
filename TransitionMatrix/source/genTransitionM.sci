

exec('../../QInfLib/LCFuct.sci',-2)
exec('../../QInfLib/Map3qb.sci',-2)


//
//  This fuction construct a  transition matrix for different maps clasical
//  or quantical 

function genTransitionMat()
    Nqb = 8;
    Nstep = "C"
    kstep = 0;
    nn = 2^Nqb;
    step = 1;


    T = zeros(nn,nn);
    so1 = swapOperation(Nqb, 1);
    so2 = so1';
    for k =1:nn;
        Rho = zeros(nn,nn)
        Rho(k,k) = 1;
        T(:,k) = TransitionVec(Rho,Nqb,step,kstep,Nstep,so1,so2);
	 mprintf("avance "+string(k/nn)+"\n")
    end
     //pause
    savematfile([Nstep+"_Nqb"+string(Nqb)+"_nstp"+string(st)+".mat"],"T")

endfunction


function v =  TransitionVec(Rho,Nqb,steps,kstep,Ncase,so1,so2);
 if Ncase == "C" then;
    kstep = 0;
    Ncase="H";
 end
 for n = 1:steps // loop for some steps 
       tmps= 0;      
       for idx = 1:Nqb  // loop for convex operation
  	  
           if kstep == 0 then;
               tmp = ClasicalStep(idx,so1,so2,Rho,Nqb,Ncase);
           else;
               tmp = QuantumStep(idx,so1,so2,Rho,Nqb,Ncase);
           end
           tmps  = tmps + tmp;
       end // end convex operation
       Rho = tmps / Nqb;

     end // end time evolution
     v = diag(Rho)
endfunction

//
// Esta funcion deberia evalores  paso en el tiempo de los mapas
// no se reviso y  si se utilizo
//
function evolT()
    loadmatfile("H_Nqb10_nstp10.mat");
    Th = T;
    loadmatfile("S_Nqb10_nstp10.mat");
    Ts = T;
    loadmatfile("C_Nqb10_nstp10.mat");
    Tc = T;

    Nstep = 60
    kstep = "S"
    Qstep = 60
    
    p = zeros(2^10,1);
    p(61) = 1; //ones(2^10,1)./2^10

    for k=1:Nstep;
        if Qstep == k then;
            if kstep =="S" then
                p = Ts*p;
	    else
	        p = Th*p;
            end
        else
	    p = Tc*p;
        end

    end
endfunction


//
// lee ordena y guardaa los eigenvalores
//
function saveData()
    loadmatfile("H_Nqb10_nstp1.mat");
    Th = T;
    loadmatfile("S_Nqb10_nstp1.mat");
    Ts = T;
    loadmatfile("C_Nqb10_nstp1.mat");
    Tc = T;
    
    [eiMh,eivh] = spec(Th);
    eivh = gsort(diag(eivh));
    realeivh = real(eivh);
    imageivh = imag(eivh);

    [eiMs,eivs] = spec(Ts);
    eivs = gsort(diag(eivs));
    realeivs = real(eivs);
    imageivs = imag(eivs);
    
    [eiMc,eivc] = spec(Tc);
    eivc = gsort(diag(eivc));
    realeivc = real(eivc);
    imageivc = imag(eivc);

    unt = file("open","N10_1EigvalsRelImagSCH.dat","unknown");
    write(unt,"#abs(eiS)  real(eiS)  imag(eiS)  abs(eiC) real(eiC)  imag(eiC) abs(eiH) real(eiH)  imag(eiH)   " );
    write(unt,[abs(eivs)  realeivs  imageivs abs(eivc) realeivc  imageivc  abs(eivh) realeivh  imageivh ],'(9f15.10)');
    file("close",unt);


endfunction



function EvalEigenVec();

    loadmatfile("H_Nqb10_nstp10.mat");
    Th = T;
    loadmatfile("S_Nqb10_nstp10.mat");
    Ts = T;
    loadmatfile("C_Nqb10_nstp10.mat");
    Tc = T;
    
    [eiMh,eivh] = spec(Th);
    [eivh,nor] = gsort(diag(eivh));
    realeivh = real(eivh);
    imageivh = imag(eivh);
    eiMh = eiMh(:,nor);
  

    [eiMs,eivs] = spec(Ts);
    [eivs,nor] = gsort(diag(eivs));
    realeivs = real(eivs);
    imageivs = imag(eivs);
    eiMs = eiMs(:,nor);

    [eiMc,eivc] = spec(Tc);
    [eivc,nor] = gsort(diag(eivc));
    realeivc = real(eivc);
    imageivc = imag(eivc);
    eiMc = eiMc(:,nor);
 pause

// vector with obs.  of all states
basisDomain =  getDomainOfBasis(10);
basisMagnetic = getMagneticMomentumOfBasis(10);
basisHammin = getHamminDistOfBasis(10);



 proEh= sum(eiMh([1,1024],:),1);
 proEc= sum(eiMc([1,1024],:),1);
 proEs= sum(eiMs([1,1024],:),1);

 fronh= basisDomain'*eiMh;
 fronc= basisDomain'*eiMc;
 frons= basisDomain'*eiMs;

 magh= basisMagnetic'*eiMh;
 magc= basisMagnetic'*eiMc;
 mags= basisMagnetic'*eiMs; 

 haminh= basisHammin'*eiMh;
 haminc= basisHammin'*eiMc;
 hamins= basisHammin'*eiMs;


pause

endfunction



function obsT()
    loadmatfile("../data/H_Nqb10_nstp10.mat");
    Th = T;
    loadmatfile("../data/S_Nqb10_nstp10.mat");
    Ts = T;
    loadmatfile("../data/C_Nqb10_nstp10.mat");
    Tc = T;

 
 proEh= sum(Th([1,1024],:),1);
 proEc= sum(Tc([1,1024],:),1);
 proEs= sum(Ts([1,1024],:),1);

// vector with obs.  of all states
basisDomain =  getDomainOfBasis(10);
basisMagnetic = getMagneticMomentumOfBasis(10);
basisHammin = getHamminDistOfBasis(10);


 fronh= basisDomain'*Th;
 fronc= basisDomain'*Tc;
 frons= basisDomain'*Ts;


 magh= basisMagnetic'*Th;
 magc= basisMagnetic'*Tc;
 mags= basisMagnetic'*Ts; 

 haminh= basisHammin'*Th;
 haminc= basisHammin'*Tc;
 hamins= basisHammin'*Ts;

pause

endfunction
