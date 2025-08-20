
// ==================================================================
// Map5qb: 
// Kraus representation for the elemental 5 qubit operation
// ==================================================================
function [lst] = Map5qb(j1,jl,jr,j2,Ncase)   // modidificada 
 

  [P0,P1,P2]=GenSupSpaceProj(j1,jl,jr,j2);
  
  id4=eye(4,4);

  //
  idSxid = kron( id4, kron([0, 1 ;  1 0], id4) );  //  

  if (Ncase=='H')
     idTid  = kron( id4, kron([1 1 ; 1 -1 ]/sqrt(2),  id4) );  // H
  elseif(Ncase=='S')
     idTid  = kron( id4, kron([1 -1 ; 1 1 ]/sqrt(2),  id4) );  // S 
  else
     disp("Error en S o H")
	 exit
  end
  //idHid  = kron( id2, kron(H(),  id2) );  //
  //idTid  = kron( id2, kron([al be ; -be al],  id2) );  // 

  

   M1 = idSxid * P1;
   M2 = P2+ idTid * P0;
  //pause
  //
  lst = list(M1, M2);  
endfunction





// ==================================================================
// Map3qb: 
// Kraus representation for the elemental 3 qubit operation
// ==================================================================
function [H] = GeneralSuperPos(p,phi,theta)
   p2 = sqrt(1-p);
   p1 = sqrt(p);
   H = [ p1               , p2*exp(%i*phi)  ;  
         p2*exp(%i*theta) ,-p1*exp(%i*(phi+theta))  ];
end
function [lst] = Map3qb(Ncase,theta)   // modidificada 
  
  id2=eye(2,2);

  idSxid = kron( id2, kron([0, 1 ;  1 0], id2) );  //  

  if (Ncase=='H')
     idTid  = kron( id2, kron([1 1 ; 1 -1 ]/sqrt(2.0),  id2) );  // H
  elseif(Ncase=='S')
     idTid  = kron( id2, kron([1 -1 ; 1 1 ]/sqrt(2.0),  id2) );  // S 
  elseif(Ncase=='G')
     idTid  = kron( id2, kron(GeneralSuperPos(0.5,theta,0) ,  id2) );  // S 
  else
     disp("Error en S o H")
	// exit
  end
  //idHid  = kron( id2, kron(H(),  id2) );  //
  //idTid  = kron( id2, kron([al be ; -be al],  id2) );  // eso era con diferentes prob

   P2 = zeros(8,8); P2(1,1) = 1 ; P2(8,8) = 1;
   P1 = zeros(8,8); P1(3,3) = 1 ; P1(6,6) = 1;
   P0 = eye(8,8) -P1-P2;
  

   M1 = idSxid * P1;
   M2 = P2+ idTid * P0;
  //pause
  //
  lst = list(M1, M2);  
endfunction






