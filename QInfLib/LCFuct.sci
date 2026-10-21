/// =====================================================
// Functions for N-qubit Linear Chain         
// =====================================================

// ==================================
// Here we definy global variables
// ==================================

// Quantum Swap gate
   Swapa = [1 0 0 0;
           0 0 1 0;
	   0 1 0 0;
	   0 0 0 1];

// ==================================
// n-qubit basis
// __________________________________
// Nqb: number of qubits
// i  : i-th element of the basis
//    : 0 -> 00...0, 1-> 00...1,...,
//    : n-1-> 11...1
// ==================================
function [vec] = nqbBasis(Nqb, i)
   dimH   = 2^Nqb;
   m      = i+1;
   vec    = zeros(dimH,1); 
   vec(m) = 1.0;
endfunction 

// ==================================
// Projector
// ==================================
function [Pn] = getProjector(Nqb, i)
   ket  = nqbBasis(Nqb,i);
   bra  = ket';
   Pn   = ket*bra;
endfunction

// ==============================================
// Generate single qubit Hadamard gate
// ==============================================
 function [pm]= Ha()
   isq2= 1.0/sqrt(2.0);
   pm=[isq2, isq2; isq2, -isq2];
 endfunction

// ==============================================
// Generate single qubit NOT gate
// ==============================================
function [mtx] = Sx()
  mtx = [0 1; 1 0];
endfunction


// ==================================================================
// MapNqb:
// This fuction is the extension of Map5qb, to be applied to a linear
// N qubit chain
// ==================================================================
function [lst] = MapNqb(Nqb,idx,Ncase,theta)
   L  = eye(2^(idx-2), 2^(idx-2));
   R  = eye(2^(Nqb-idx-1), 2^(Nqb-idx-1));
   //
   lst0 = Map3qb(Ncase,theta);
   lst  = list();
   for element = lst0
     new = kron(L,kron( element,R));
     lst($+1) = new;
   end
endfunction


// ==================================================================
// MapNqb2:
// This fuction is the extension of Map5qb, to be applied to a linear
// N qubit chain
// ==================================================================
function [lst] = MapNqb2(Nqb,j1,jl,jr,j2,Ncase)
  // L  = eye(2^(indx-2), 2^(indx-2));
   R  = eye(2^(Nqb-5), 2^(Nqb-5));
   //
   lst0 = Map5qb(j1,jl,jr,j2,Ncase);
   lst  = list();
   for element = lst0
     new = kron(R, element);
     lst($+1) = new;
   end
endfunction

// ==================================================================
// MapNqbClasic:
// This fuction is the extension of Map5qb, to be applied to a linear
// N qubit chain
// ==================================================================
function [GT] = MapNqbClasic(Nqb,idx,Ncase)
   L  = eye(2^(idx-2), 2^(idx-2));
   R  = eye(2^(Nqb-idx-1), 2^(Nqb-idx-1));
   //
   lst0 = Map3qb(Ncase);
   if idx==1;
       L = 1;
     //  R  = eye(2^(Nqb-3), 2^(Nqb-3));
   end
   if idx==Nqb;
       R = 1;
      // L = eye(2^(Nqb-3), 2^(Nqb-3));
   end
   T = 0;
   for element = lst0
     T = T + abs(element).^2;
   end
    GT = kron(L,kron(T,R));
endfunction


// ==================================================================
// applyMap: 
// transform a density matrix rho ==> rho'=Sum_j Kj rho K_j^dgr
// INPUT DATA:
// KrausOperators : a 'list(K1,...,Km)' containing the Kraus elements
// rho            : initial density matrix
// OUTPUT DATA:
// newRho         : new density matrix   
// ==================================================================
function [newRho] = applyMap(KrausOperators, rho)
   newRho = 0.0;
   for element = KrausOperators
      //tmp    = element * rho;
      newRho = newRho  + element*rho*(element');
   end
endfunction

// ==============================================
// getBinaryPureState: 
// ______________________________________________ 
// rst   : random number bewteen: m <= rst <= n 
// bst   : binary representation of "rst" at the
//         Nqb basis. 
// qst   : projector: qst = |bst><bst|
// ==============================================
function [bst, qst] = getRandomBaseState(Nqb)
   m   = 0;
   n   = 2^(Nqb)-1;
   rst = floor(m + rand(1,1)*(n-m+1));
   bst = dec2bin(rst,Nqb);
   qst = getProjector(Nqb,rst);
endfunction 



// =====================================================
// getDomainNumber
// -----------------------------------------------------
// Return the number of domains of the binary represent-
// ation of one state of the basis.
// =====================================================
function [dnum] = getDomainNumber(binState)
   dnum = 0;
   dim  = length(binState);
   for j = 1:dim-1 
      if (part(binState, j)<>part(binState, j+1)) then
         dnum = dnum + 1;
      end 
   end 
   if (part(binState, dim)<>part(binState, 1)) then
      dnum = dnum +1;
   end
   //if dnum==0 then
   //   dnum = 1;
   //end
endfunction

// =====================================================
// getDomainOfBasis
// -----------------------------------------------------
// Returns an array with the number of domains for each
// state of the basis {|00...0>, |0...01>,...,|11...1>}
// -----------------------------------------------------
function [dom] = getDomainOfBasis(Nqb)
   dimH = 2^Nqb;
   for j=0:dimH-1 
      str = dec2bin(j, Nqb);
      dom(j+1) = getDomainNumber(str);
      clear str;
   end
endfunction 

// ==============================================
// getMagneticMomentum
// ______________________________________________ 
// Return the total magnetic momentum of a chain
// of N-qubits.
// ==============================================
function [gmM] = getMagneticMomentum(binState)
   gmM = 0;
   for j = 1:length(binState)
      if part(binState,j)=='0' then
         gmM = gmM + 1;
      else 
         gmM = gmM - 1;
      end 
   end 
endfunction 

// =====================================================
// getMagneticMomuntumOfBasis
// -----------------------------------------------------
// Returns an array with the magnetic momentum for each
// state of the basis {|00...0>, |0...01>,...,|11...1>}
// -----------------------------------------------------
function [dom] = getMagneticMomentumOfBasis(Nqb)
   dimH = 2^Nqb;
   for j=0:dimH-1 
      str = dec2bin(j, Nqb);
      dom(j+1) = abs( getMagneticMomentum(str))/Nqb;
      clear str;
   end
endfunction 

// ==============================================
// getHamminDistance
// ______________________________________________ 
// Return the total magnetic momentum of a chain
// of N-qubits.
// ==============================================
function [Hdis] = getHamminDistance(binState)
   Hdis = 0;
   for j = 1:length(binState)
      if part(binState,j)=='0' then
         Hdis= Hdis + 1;
      end
   end
   if Hdis > length(binState)/2
       Hdis= length(binState) - Hdis;
   end

endfunction 

// =====================================================
// getHamminDistOfBasis
// -----------------------------------------------------
// Returns an array with the magnetic momentum for each
// state of the basis {|00...0>, |0...01>,...,|11...1>}
// -----------------------------------------------------
function [dom] = getHamminDistOfBasis(Nqb)
   dimH = 2^Nqb;
   for j=0:dimH-1 
      str = dec2bin(j, Nqb);
      dom(j+1) = getHamminDistance(str) ;
      clear str;
   end
endfunction 



// ====================================================================
// getInitialStates: 
// This function returns a list of initial quantum pure states from the
// basis B:={|00...0>,|00...01>,...,|11...1>} 
// input data:
// Nqb          : # of qubits in the chain.
// numberStates : # of states in the list.
// output data:
// lqs  : variable of kind struct with the following fields
//      : lqs := {binary, magnetization, quantumState}.
//      : quantumstate ==> vector representation of the state |psi>.
//      : binary       ==> binary representation of the state |psi>.
//      : magnetization==> "0" or "1", if Nqb is "even" or "odd". 
// --------------------------------------------------------------------
function [lqs] = getInitialStates(Nqb, numberStates)
   // ==============================================
   // choose magnetization 0 if Nqb is even and 1 if
   // Nqb iss odd.
   // |0> ==> spin up
   // |1> ==> spin down
   // ----------------------------------------------
   if (modulo(Nqb, 2)==0) then 
      numZeros = Nqb/2;      
      mu       = 0;   // for magnetization 0
   else
      numZeros = (Nqb + 1)/2;
      mu       = 1;   // for magnetization 1
   end
   // ==============================================
   vc = zeros(1, Nqb);
   vc(numZeros+1:Nqb) = 1;
   // ==============================================
   // Make different permutations of the vector vc
   // ----------------------------------------------
   mvc = grand(numberStates, 'prm', vc);

   // ============================================================================
   // Save initial states in a variable of kind list called "initialState"
   // ____________________________________________________________________________
   dimH = 2^(Nqb);
   for i = 1:numberStates 
      // ======================================
      // Binary representation of initial state
      // 
      bn  = ' ';
      for j = 1:Nqb
         bn = bn + string(mvc(i,j));
      end 
      
      // ===============================================
      // vector representation for the initial states
      // 
      j_idx     = bin2dec(bn);
      //rows_cols = [j_idx+1, 1]; // sparse version 
      //non_zeros = [1];
      //mn        = [dimH, 1];
      //   qSt    = sparse(rows_cols, non_zeros, mn);
      //2
      //qSt       = getBasisNqubits(j_idx+1, Nqb);
      qSt = getProjector(Nqb, j_idx);
      // ===================================================================
      // Save initial states in a variable of kind struct with the following
      // fields:
      // ___________________________________________________________________
      //
      lqs(i) = struct('binary', bn, 'magnetization', mu,'matrix', qSt);
   end

endfunction 

// ==================================================================
// bin2projector:
//
function [prj] = bin2projector(bn, Nqb)
   dcimal = bin2dec(bn);
      prj = getProjector(Nqb, dcimal);
endfunction

//function = printInitialState(listStates)
//   disp("===================================================")
//   print(%io(2),"initial states with equal magnetic momentum")
//   disp("===================================================")
//  
//   printf("#   binary      magnetization \n")
//   for j = 1:indk
//       printf("%2d  " + listStates.binary(j) + "     %3d \n",..
//       j, listStates.magnetization(j))
//   end 
//endfunction 


// ==============================================
// projectorToBinary
// ______________________________________________ 
//
function [binary] = projectorToBinary(projector, Nqb)
   sp = sparse(projector);
   [indx, mn, v] = spget(sp);
   binary = dec2bin(indx(1)-1,Nqb);
endfunction 


// ==============================================
// swapOperation
// ______________________________________________ 
// 
// ==============================================
function [so] = swapOperation(Nqb, idx)
   so = 1;
   select idx 
   case 1 then
      for j=1:Nqb-1
          L  = eye(2^(Nqb-j-1),2^(Nqb-j-1));    
          R  = eye(2^(j-1),2^(j-1));
          so = so * kron(L,kron(Swapa,R));
      end 
   case 2
      for j=1:Nqb-1
          L  = eye(2^(j-1),2^(j-1));
          R  = eye(2^(Nqb-j-1),2^(Nqb-j-1));    
          so = so * kron(L,kron(Swapa,R));
      end 
   else 
      print(%io(2),"Choose a valid case: idx = 1 or 2")
   end 
endfunction  

// ============================================================================
// Swap operations.
// Apply successively swap operations to permute the first element 
// of the chain with the last one.
// input data  : 
//   Nqb       : # of qubits in the chain
// output data : 
//   prm       : sparse matrix that change the first and the last element of
//             : the chain 
// ____________________________________________________________________________
//
function [prm] = permuteChain(Nqb)
   dimH     = 2^Nqb;
   prm      = speye(dimH, dimH);
   
   for j = 1:(Nqb-1)
      spid = speye(2^(j-1), 2^(j-1));
      spzr = spzeros(2^(j-1), 2^(j-1));
   
       B11 = [spid,spzr;spzr,spzr];
       B12 = [spzr,spzr;spid,spzr];
       B21 = [spzr,spid;spzr,spzr];
       B22 = [spzr,spzr;spzr,spid];
   
      spswid = [B11,B12;B21,B22];
   
      sp_tmp = spzeros(dimH, dimH);
      for k = 1:2^(Nqb-j-1)
          m = (2^(j+1))*k-(2^(j+1)-1);
          n = (2^(j+1))*k;
          //
          sp_tmp(m:n,m:n) = spswid;
      end 
      prm = prm * sp_tmp;
      prm = full(prm);
   end 
endfunction




// ==============================================
// This function generate an uniformly distribu-
// ted integer in the range [m,n] (including the 
// endpoints).
// To avoid the endpoints of the chain we 
// choose m=2 and n=Nqb-1. 
// Nqb    : integer, # of qubits in the chain.
// nrqn   : integer, random qubit selected.
// ==============================================
function [nrqb] = selectRandomqb(Nqb)
   m = 1;
   n = Nqb;
   nrqb = floor(m + rand(1,1)*(n-m+1));
endfunction

// ==============================================
// getTrace:
// tr[Rho]
// ==============================================
function [tr] = getTrace(Rho)
   tr = trace(Rho);
endfunction 

// ==============================================
// getPurity:
// tr[Rho^2]
// ==============================================
function [P] = getPurity(Rho)
   P = trace(Rho*Rho);
endfunction 

// ==============================================
// getCoherence:
// 2 * ( Sum_{j/=k} |Rho_{jk}| )  
// ==============================================
function [cohe] = getCoherence(Rho)
   tmp  = abs(Rho);
   cohe = max(0, (sum(tmp)-1.0));
endfunction 

// ==============================================
// getDomains: 
// Compute <dom> = Sum_{j} #(j)* rho_{jj}
// #(j) : number of domains of j-th basis confi-
// uration  (0 <= j <= 2^N - 1)
// ==============================================
function [dm] = getDomain(Rho, BasisDomain)  
   dRho = diag(Rho);
   dm   = dRho' * BasisDomain;
endfunction

// ==============================================
// saveDensityMatrix:
// save the matrix elements of Rho
// ==============================================
function [] = saveDensityMatrix(Rho, dir, label)
   filename = dir+string(label)+'.ou';
   unt = file('open', filename, 'unknown')
   dim = size(Rho, 1);
   for i = 1:dim
      write(unt, Rho(i, :), '('+string(dim)+'e16.6)');
   end
   file('close', unt)
endfunction

// ==============================================
// getDiagonalElements:
// This function returns all diagonal elments of
// Rho different from zero.
// ==============================================
function [indx, dElem] = getDiagonalElements(Rho)
   diagonal         = diag(Rho);
   [diagonal,vindx] = gsort(diagonal); // sort in decreasing order  
   m = 1; // local index
   while %t,
      if diagonal(m)==0 | m>length(diagonal) then
         break
      end
      dElem(m) = diagonal(m);
      indx(m)  = vindx(m);
      m = m + 1;
   end 
endfunction 



// ==============================================
// Funciones agregadas para H.B
// ==============================================






// ==============================================
// SwapSpinktomPos(k,l,Nqb):
// This function swap to spin from k position to
// l position where l<k
// ==============================================
function so=SwapSpinktolPos(k,l,Nqb)
	
	so=1;
	//for i=k:-1:l+1;
	for i=k+1:l;
		L=eye(2^(i-2),2^(i-2));
		R=eye(2^(Nqb-i),2^(Nqb-i));
        
		so=kron(L,kron(Swapa,R))*so;
		//so=so*kron(L,kron(Swapa,R));

	end

endfunction


//dec2bin(find((soM5*qrbas(10,bin2dec('0000010100')+1 ) )==1 )-1,10)
//M= Mov5Spins(1,2,3,4,5,10)

// dec2bin(find(SwapSpinktolPos(4,1,4)*qrbas(4,bin2dec("0101")+1)==1)-1,4)
   //   for j=1:Nqb-1
   //       L  = eye(2^(Nqb-j-1),2^(Nqb-j-1));    
   //       R  = eye(2^(j-1),2^(j-1));
   //       so = so * kron(L,kron(Swapa,R));
	//  end


// ==============================================
// Mov5Spins(ks1,ks2,ks3,ks5,Nqb)
// Move five spins from different positions ksi to
// first five positions, in this ordere
// ks1,ks2,ks3,ks4,ks5,ksj,...
// ==============================================
function soM5=Mov5Spins(ks1,ks2,ks3,ks4,ks5,Nqb)

    idxS =[ks5,ks4,ks3,ks2,ks1]
    idxN =[1:Nqb];

	soM5=1;
    for i=1:5
        t =find(idxN==idxS(i));
        soM5 =SwapSpinktolPos(t,Nqb-i+1,Nqb)*soM5;
      //  idxN(i+1:t) =idxN(i:t-1);
	 //	idxN(i) =idxS(i);

            idxN(t:Nqb-i) =idxN(t+1:Nqb-i+1);
	    idxN(Nqb-i+1) =idxS(i);
	end
	

endfunction

// dec2bin(find(Mov5Spins(2,3,4,5,6,6)*qrbas(6,bin2dec("010101")+1)==1)-1,6)

// dec2bin(find(Mov5Spins(1,7,8,9,10,10)*qrbas(10,bin2dec("0111110000")+1)==1)-1,10)




// ==============================================
// GenSupSpacesProj(j1,jl,jr,j2)
// with the value of interactions spin-spin
// this function generete a proyectos for three
// supspaces, P0(dE=0),P1(dE<0),P2(dE>0)
// ==============================================
function [P0,P1,P2]=GenSupSpaceProj(j1,jl,jr,j2)

	s1=kron(ones(2^(0),1),[-ones(2^4,1);ones(2^4,1) ]);
	sl=kron(ones(2^(1),1),[-ones(2^3,1);ones(2^3,1) ]);
	sk=kron(ones(2^(2),1),[-ones(2^2,1);ones(2^2,1) ]);
	sr=kron(ones(2^(3),1),[-1;-1;1;1]);
	s2=kron(ones(2^(4),1),[-1;1]);
	
	dE=2*sk.*(j1*s1+ jl*sl + jr*sr+ j2*s2);

	p0=find(abs(dE)<0.5);  // P0 super pos DE=0
	p1=find(dE<-1);        // P1  cambio seguro
	p2=find(dE>1);         // nada

	id=eye(2^5,2^5);

 	P0=zeros(2^5,2^5);
	P1=zeros(2^5,2^5);
	P2=zeros(2^5,2^5);


	P0(p0,:)=id(p0,:)
	P1(p1,:)=id(p1,:)
	P2(p2,:)=id(p2,:)


endfunction





// ==============================================
// InteracTok(k,RelPad,Jlr)
// One spin k have fourt interactions with others
// fourt spins, this function get us this 
// interactinos
// ==============================================
function [j1,jl,jr,j2,s1,s2]=InteracTok(k,RelPad,Jlr)

	jl=Jlr(k,1);jr=Jlr(k,2);
	
	t1=find(RelPad(:,1)==k);

	if (size(t1,2)==2)
		j1=Jlr(t1(1),1);
		j2=Jlr(t1(2),1);	

		s1=t1(1);
		s2=t1(2);

	elseif(size(t1,2)==1)
		j1=Jlr(t1(1),1);
		
		t2=find(RelPad(:,2)==k);
		j2=Jlr(t2,2),
	
		s1=t1;
		s2=t2;
	else
		t2=find(RelPad(:,2)==k);
		
		j1=Jlr(t2(1),2);
		j2=Jlr(t2(2),2);

		s1=t2(1);
		s2=t2(2);
	end



endfunction



// ==============================================
// Energy2p2h(RelPad,Jlr,Nqb)
// Energy of all states of a graph with RelPad 
// conections and Jlr values of interaction
// ==============================================
function E=Energy2p2h(RelPad,Jlr,Nqb)

    s=zeros(2^Nqb,Nqb)
    for k=1:Nqb
    	s(:,k)=kron(ones(2^(k-1),1),[-ones(2^(Nqb-k),1);ones(2^(Nqb-k),1) ]);
    end

    E=zeros(2^(Nqb),1);
    for k=1:Nqb
    	E(:,1)=E(:,1)-s(:,Nqb-k+1).*(Jlr(k,1)*s(:,Nqb-RelPad(k,1)+1)+ Jlr(k,2)*s(:,Nqb-RelPad(k,2) +1 ) )
    end


endfunction



//
// =============================================
//  funcion para contar los elementos diferentes
//  de cero en rho y hace cero elementos pequeños 
//  fijados a mano
// ============================================
//
function [ntrR,nRho,Rho] = ElementNonZerosof(Rho)
   trR = diag(Rho);
   ntrR = sum( abs(trR) > 1e-5);
   t = diag(trR);
   OutDRho = Rho - t;
   nRho = sum(abs(OutDRho) > 1e-5) ;
   
  // OutDRho(find( abs(OutDRho)< 1e-5 )) = 0;
  // Rho = OutDRho + t;
endfunction



// ==============================================
// QuantumStep(idx,so1,so2,Rho,Nqb,Ncase);
//  
// 
// ==============================================
function [tmp] = QuantumStep(idx,so1,so2,Rho,Nqb,Ncase,theta);
    if (idx ==1) then;
        nidx = 2;
        tmp = so2*Rho*so1;
    elseif (idx == Nqb) then;
        nidx = Nqb-1;
        tmp = so1*Rho*so2;
    else
        tmp = Rho;
        nidx = idx;
    end

    lstKraus   = MapNqb(Nqb,nidx,Ncase,theta);
    tmp        = applyMap(lstKraus, tmp);

    if (idx ==1) then;
        tmp = so1*tmp*so2;
    elseif (idx == Nqb) then;
        tmp = so2*tmp*so1;
    end

end


// ==============================================
// ClasicalStep(idx,so1,so2,Rho,Nqb,Ncase);
// Clasical step with T. matrix and vector of 
// probilities
// ==============================================
function [ntmp] = ClasicalStep(idx,so1,so2,Rho,Nqb,Ncase);
    if (idx ==1) then;
         nidx = 2;
	 tmp = so2*Rho*so1;
    elseif (idx == Nqb) then;
        nidx = Nqb-1;
	tmp = so1*Rho*so2;
    else
        tmp = Rho;
	nidx = idx;
    end
     
    T = MapNqbClasic(Nqb,nidx,Ncase);
    p = diag(tmp);
   // pause
    np = T*p;
    Rtmp = diag(np);

    if (idx ==1) then;
        ntmp = so1*Rtmp*so2;
    elseif (idx == Nqb) then;
    	ntmp = so2*Rtmp*so1;
    else;
        ntmp = Rtmp;
    end

end



function  [np] = CStep(idx,so1,so2,p,Nqb);
   

    if idx ==1 then;
        nidx =  2;
        np = so2*p;
    elseif idx == Nqb then;
        nidx = Nqb-1;
        np = so1*p;
    else
	nidx = idx;
	np = p;
    end


    nb = 2^(nidx-2);
    sb = 2^(Nqb-nidx-1);
    aux = 2^(Nqb-nidx+2); 
    
    for k=1:nb;
        vmin = (k-1)*aux; 
    	np(vmin+1:vmin + sb) = np(vmin+1:vmin + sb) + np(vmin+1+2*sb:vmin +3*sb); 
        np(vmin+1+1*sb:vmin +2*sb) = 0.5*np(vmin+1+1*sb:vmin +2*sb) + 0.5*np(vmin+1+3*sb:vmin +4*sb)  ;
	np(vmin+1+2*sb:vmin +3*sb) = 0;
	np(vmin+1+3*sb:vmin +4*sb) = np(vmin+1+1*sb:vmin +2*sb);

	np(vmin+1+7*sb:vmin +8*sb) = np(vmin+1+7*sb:vmin +8*sb) + np(vmin+1+5*sb:vmin +6*sb);
	np(vmin+1+6*sb:vmin +7*sb) = 0.5*np(vmin+1+6*sb:vmin +7*sb) + 0.5*np(vmin+1+4*sb:vmin +5*sb);
	np(vmin+1+5*sb:vmin +6*sb) = 0;
	np(vmin+1+4*sb:vmin +5*sb) = np(vmin+1+6*sb:vmin +7*sb)
    end

    if idx ==1 then;
        np = so1*np;
    elseif idx == Nqb then;
        np = so2*np;
    end


end

// =====================================================
// getWalkPosition
// -----------------------------------------------------
// Return the number were the state has a frotiner
//  
// =====================================================
function [wlpos]=IsingToWalker(binState)
   dim  = length(binState);
   wlpos = [-dim/2 -dim/2];
   for j = 1:dim-1 ;
      if (part(binState, j)<>part(binState, j+1)) then	 
	 if part(binState,j)=="0" then 
	      wlpos(1) = j-dim/2
	 else
              wlpos(2) = j  -dim*(j>dim/2)  ;  
         end
      end 
   end 
   if (part(binState, dim)<>part(binState, 1)) then
      if part(binState,dim) == "0" then;
          wlpos(1) = dim/2
      else
          wlpos(2) = 0  ;
      end
   end
// if part(binState,1)=="0"  & wlpos(1)==-dim/2 then;
//     wlpos = [-dim/2,0];
// end
// wlpos = wlpos - [dim/2, dim]
endfunction

// =====================================================
// Return the number were the state has a frotiner 
// this functions for more frontiers
// =====================================================
function [wlpos]=IsingToWalkers(binState)
  dim  = length(binState);
  wlpos = zeros(1,dim);
  contw = 1;

  for j = 1:dim-1 ; // recorre la string
    // revisa si es una frontera
    if (part(binState, j)<>part(binState, j+1)) then 
      wlpos(contw) = j;
      // revisa si la primer fontera encontrada es 01 o 10
	  if part(binState,j)=="0" & contw == 1  then 
        firstw = 0;
	  elseif part(binState,j)=="1"  & contw == 1  then 
        firstw = 1;
      end
    contw = contw +1;
    end 
  end 

  // revisa si hay frontera entre el primer spin y el ultimo
  if (part(binState, dim)<>part(binState, 1)) then
    wlpos(contw) = dim;
    contw = contw+1;
  end

 // si la primer frontera es de tipo 1, en realidad es la 
 // ultima 
  if contw>1 then
  if firstw == 1  & contw ~= 1 then
    shiftidx = [2:contw-1,1] ;
    wlpos = wlpos(shiftidx);
  else 
    wlpos = wlpos([1:contw-1]);
  end
  else 
    wlpos = 0
  end
  


// if part(binState,1)=="0"  & wlpos(1)==-dim/2 then;
//     wlpos = [-dim/2,0];
// end
// wlpos = wlpos - [dim/2, dim]
endfunction



//===================================================
//  function para pasar un vector de estados con camiantes
//  a las posiciones de los camiantes 
//===================================================
function  [count] = allwalks(p,N)
    t = find(p~=0);
    t2 = size(t,2);
    count = list();
    for k=1:t2;
      str = dec2bin(t(k)-1,N);
	  wlpos = IsingToWalker(str);
      count($+1) = [wlpos  p(t(k))];
    end
end

function  [count] = allwalks4(p,N)
    t = find(p~=0);
    t2 = size(t,2);
    count = list();
    for k=1:t2;
      str = dec2bin(t(k)-1,N);
	  wlpos = IsingToWalkers(str);
      count($+1) = [wlpos  p(t(k))];
    end
end



function [rhowa] = Rhoallwalks(rho,N);
  [a,b] = find(rho~=0);
  t = size(a,2);
  rhowa = zeros(t,5); 
  
  for k=1:t
     trk = dec2bin(a(k)-1,N);
     trb = dec2bin(b(k)-1,N);
     wk = IsingToWalker(trk);
     wb = IsingToWalker(trb);
     rhowa(k,:) = [wk wb rho(a(k),b(k))];
  end
end


//===================================================
//  function para pasar un vector de estados de isings
// con 2 dominios 
//  a las posiciones de los camiantes 
//===================================================
function  [count] = allwalks2dom(domidx,p,N)
    t = find(p~=0);
    t2 = size(t,2);
    count = zeros(t2,3);
    for k=1:t2;
        str = dec2bin(domidx(t(k))-1,N);
	wlpos = IsingToWalker(str);
        count(k,:) = [wlpos  p(t(k))];
    end

end
