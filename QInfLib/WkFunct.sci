//===================================================
// Funciones para los camianates y los intentos
// de camianates cuánticos
//===================================================


//===================================================
// Camiante clasico un paso sobre el vector
// paso a la izquierda con prob l
// paso a la derecha con prob r
// no se mueve con prob 1-l-r
//===================================================
function [fp] = PasoCwalk(p,l,r)
   n = size(p,1);
   c = 1 - r -l;
   fp = zeros(n,1);
   for k = 2:n-1;
      fp(k) =  p(k-1)*l + p(k)*c + p(k+1)*r;  
   end
   fp(1) = p(1)*c+p(2)*l;
   fp(n) = p(n)*c+p(n-1)*r;
end



//===================================================
// Genera las matrice L y R para el paso a la izquierda
// y la derecha de forma local
// n tamanio del espacio
// p posicion donde se quire hacer el paso
//====================================================
function [L,R] = Cwalkstep(n,p)
  
   block = ones(2,2)*0.5;

   L = eye(n,n);
   R = eye(n,n);
   L(p-1:p,p-1:p) = block;
   R(p:p+1,p:p+1) = block;

end


//===================================================
// General operador de kraus? unitario para la versión
// de forma local
// n tamño del espacio
// p posición donde se queire hacer el paso
// Ncase operador a usar
//===================================================
function [L,R] = Qwalkstep(n,p,Ncase)

    if Ncase == "H" then;
        op = [1 1 ; 1 -1]./sqrt(2);
    elseif Ncase == "S"  then;
        op = [1 -1 ; 1 1]./sqrt(2);
    else
        disp("Error en Ncase")
        exit
    end
    L = eye(n,n);
    R = eye(n,n);
    L(p-1:p,p-1:p) = op;
    R(p:p+1,p:p+1) = op;

end


// //===================================================
// // calcula varianza del camiante prob es la matriz
// // formada por los vectores de probabilidad
// // donde donde cada columna es la prob para un tiemp
// //===================================================
// function [x,m1,var] = variancewalker(prob)
  
//     [nx,nt] = size(prob);
//     x(1:nx) = [-nx/2+1:nx/2];
//     m1 = x*prob;
//     m2 = x.^2*prob;
//     var = m2-m1.^2;
    
// end



//===================================================
// calcula varianza del camiante prob es la matriz
// formada por los vectores de probabilidad
// donde donde cada columna es la prob para un tiempo
//===================================================
function [x,m1,m2,m3,m4] = variancewalker(prob)
  
    [nx,nt] = size(prob);
    x(1:nx) = [-nx/2+1:nx/2];
    t = sum(prob,1);
    for k=1:nt;
    	prob(:,k) = (1/t(k)).*prob(:,k);
    end
    m1 = x*prob;
    m2 = x.^2*prob;
    m3 = x.^3*prob;
    m4 = x.^4*prob;
    var = sqrt(m2-m1.^2);
    
end


//===================================================
// genera las matrice L y R para el paso a la izquierda
// y la derecha de forma local
// n tamanio del espacio
// p posicion donde se quire hacer el paso
//====================================================
function [L,R] = Cwalkstep(n,p)
  
   block = ones(2,2)*0.5;

   L = eye(n,n);
   R = eye(n,n);
   L(p-1:p,p-1:p) = block;
   R(p:p+1,p:p+1) = block;

end

function [H] = GeneralSuperPos(p,alpha,beta)
   p2 = sqrt(1-p);
   p1 = sqrt(p);
   H = [ p1*exp(-%i*(alpha+beta)/2) , -p2*exp(-%i*(alpha-beta)/2)  ;  
         p2*exp( %i*(alpha-beta)/2) ,  p1*exp( %i*(alpha+beta)/2)  ];

end

// =================================================
// Operadores de  kraus para walker perezoso
// con probabilidad arbitraria
// pl  prob. left
// pnm prob no move
// con condiciones periodicas 
// =================================================
function [k1,k2,k3] = KrausLWalker(N,pnm,Nc);

  k1 = eye(N,N);
  k2 = eye(N,N);
  k3 = eye(N,N);
//  t  = eye(N,N);
  a = sqrt(1-pnm);
  b = sqrt(2*pnm-1);
  if Nc == "H" then
     op = [-1 1 ; 1 1]./sqrt(2);
  elseif Nc == "H2" then
     op = [1 1 ; 1 -1]./sqrt(2);
  elseif Nc == "S" then
     op = [1 -1; 1 1]./sqrt(2);
  else;
     disp("Error en operdor H o S")
     //quit();
     break;
  end
  for k=1:2:N;
     k1(k:k+1,k:k+1) = op;
  end
  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k2(1,1) = op(2,2);
  k2(N,N) = op(1,1);
  k2(N,1) = op(1,2);
  k2(1,N) = op(2,1);
  k1 = k1*a;
  k2 = k2*a;
  k3 = k3*b;
end
function [k1,k2,k3] = KrausWalker(N,pnm,Nc);

  k1 = eye(N,N);
  k2 = eye(N,N);
  k3 = eye(N,N);
//  t  = eye(N,N);
  a = sqrt(pnm);//sqrt(1-pnm);
  b = sqrt(1-pnm);//sqrt(2*pnm-1);
  if Nc == "H" then
     op = [-a  b ; b a]./sqrt(2);
  elseif Nc == "H2" then
     op = [a b ; b -a]./sqrt(2);
  elseif Nc == "S" then
     op = [a -b; b a]./sqrt(2);
  else;
     disp("Error en operdor H o S")
     //quit();
     break;
  end
  for k=1:2:N;
     k1(k:k+1,k:k+1) = op;
  end
  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k2(1,1) = op(2,2);
  k2(N,N) = op(1,1);
  k2(N,1) = op(1,2);
  k2(1,N) = op(2,1);
//  k1 = k1*a;
//  k2 = k2*a;
//  k3 = k3*b;
end
function [k1,k2] = GeneralKrausWalker(N,p,alpha,beta);

  k1 = eye(N,N);
  k2 = eye(N,N);
  op = GeneralSuperPos(p,alpha,beta);
  for k=1:2:N;
     k1(k:k+1,k:k+1) = op./sqrt(2);
  end
  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k2(1,1) = op(2,2)./sqrt(2);
  k2(N,N) = op(1,1)./sqrt(2);
  k2(N,1) = op(1,2)./sqrt(2);
  k2(1,N) = op(2,1)./sqrt(2);
end
function [k1,k2] = CombinatedKrausWalker(N,p,indxcut);

  k1 = eye(N,N);
  k2 = eye(N,N);
  
  op1 = real(GeneralSuperPos(p,0,0));
  op2 = real(GeneralSuperPos(p,%pi,0));
  for k=1:2:N/2+2*indxcut-2;
     k1(k:k+1,k:k+1) = op1./sqrt(2);
  end
  idx1 = 1;
  if modulo(N,4)~=0 then; idx1 = 2; end 
  for k=N/2+idx1+indxcut*2-2:2:N;
     k1(k:k+1,k:k+1) = op2./sqrt(2);
  end
  //k2(2:N-1,2:N-1) = k1(3:N,3:N);
  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k2(1,1) = op2(2,2)/sqrt(2);
  k2(N,N) = op2(1,1)/sqrt(2);
  k2(N,1) = op2(1,2)/sqrt(2);
  k2(1,N) = op2(2,1)/sqrt(2);
end
function [k1,k2,sq] = RandomKrausWalker(N,p);

  k1 = eye(N,N);
  k2 = eye(N,N);
  sq = grand(1,N/2,"uin",0,1)
  op1 = real(GeneralSuperPos(p,0,0));
  op2 = real(GeneralSuperPos(p,%pi,0));
  cont = 1;
  for k=1:2:N;
     if sq(1,cont) == 0 then
         k1(k:k+1,k:k+1) = op1./sqrt(2);
     else
         k1(k:k+1,k:k+1) = op2./sqrt(2);
     end
     cont = cont+1;
  end
  
  //k2(2:N-1,2:N-1) = k1(3:N,3:N);
  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k2(1,1) = op2(2,2)/sqrt(2);
  k2(N,N) = op2(1,1)/sqrt(2);
  k2(N,1) = op2(1,2)/sqrt(2);
  k2(1,N) = op2(2,1)/sqrt(2);
end
function [k1,k2] = KrausWalkerVariante(N,p,phi,theta);

  k1 = zeros(N,N);
  k2 = zeros(N,N);
    
  a = sqrt(p);
  r = sqrt((1-p)/4)
  for k=1:N-1;
    k1(k,k) = a;
    k1(k,k+1) = r;
    k1(k+1,k) = r;
    k2(k,k+1) = -r;
    k2(k+1,k) = r;
    if modulo(k,2)==0 then;
      k1(k,k) = -a;
    end
  end
  k1(N,N) = -a;
  k1(N,1) = r;
  k1(1,N) = r;
  k2(N,1) = -r;
  k2(1,N) = r;
end


// =================================================
// Operadores de kraus para dos caminates con la forma 
//  kwi  =  t K1 (x) Id  
//  kwi  =  t K2 (x) Id  
//  kwi  =  t K3 (x) Id  
//  kiw  =  t Id (x) k1  
//  kiw  =  t Id (x) k2  
//  kiw  =  t Id (x) k3  
// =================================================
function [K11,K12,K13,K21,K22,K23] = KraustwoLWalkers(N,Nc,Nc2)
   [k11,k12,k13]= KrausLWalker(N,(N-2)/N,Nc);
   [k21,k22,k23]= KrausLWalker(N,(N-2)/N,Nc2);
   Id = eye(N,N);
   t = 1/sqrt(2);
   K11 =  t*(kron(k11,Id));
   K12 =  t*(kron(k12,Id));
   K13 =  t*(kron(k13,Id));

   K21 =  t*(kron(Id,k21));
   K22 =  t*(kron(Id,k22));
   K23 =  t*(kron(Id,k23));
end


//==================================================
// pseudo traza sobre el segundo camiante
//==================================================
function [w1] = psutrace(walkers,w,Poi,Pof)
   w1 = zeros(Pof - Poi+1,1);
   for k=Poi:Pof;
       w1(k-Poi+1) = sum(walkers(walkers(:,w)==k,3))
   end
end


// =================================================
// Representacion vectorial de la posicion de un
// caminante donde tiene N espacios accesibles
// =================================================
function w = ketW(pos,N)
    w = zeros(N,1);
    w(pos) = 1;
end

// =================================================
// Representacion vectorial de la posicion de dos
// camiantes con N espacios accesibles
// =================================================
function ww = ketWW(pos1,pos2,N)
    ww = kron(ketW(pos1,N),ketW(pos2,N));
end

// =================================================
// Matriz de densidad de de dos camiantes
// |kpos1,kpos2  x bpos1, bpos2  |
// =================================================
function pw = kbW(kpos1,kpos2,bpos1,bpos2,N)
    pw = ketWW(kpos1,kpos2,N)*ketWW(bpos1,bpos2,N)';
end

// =================================================
// Representacion en kets (posiciones) de dos
// caminantes  y su probabilidad  dado
// el vector de probabilidad conjunta
// =================================================
function st =vectokets(p,N);
    [a,b] = find(p~=0);
    w2 = (modulo(a,N)==0).*N + (modulo(a,N)~=0).*modulo(a,N);
    w1 = floor(a/N)+ (w2~=N).*1	;
    st = [w1',w2',p(a)];
end

// =================================================
//  función para reescribir una matriz de densidad 
//  para un sistema de dos camiantes w1 (x) w2 
//  y regresa  un array de la siguiente forma 
//
// [ket_w1  ket_w2  bra_w1 bra_w2 rho(| w1,w2 x w1,s2|) ]
// =================================================
function [ktbr] = rhotokets(rho,N);
    [a,b] = find(rho~=0);
    ktbr = zeros(size(a,2),5)
    w2k = (modulo(a,N)==0).*N + (modulo(a,N)~=0).*modulo(a,N);
    w1k = floor(a/N)+ (w2k~=N).*1;	;
    w2b = (modulo(b,N)==0).*N + (modulo(b,N)~=0).*modulo(b,N);
    w1b = floor(b/N)+ (w2b~=N).*1;
    for k=1:size(w2k,2);
       ktbr(k,:) = [w1k(k),w2k(k),w1b(k),w2b(k),rho(a(k),b(k))];
    end

end


// =================================================
// Local proyecto to annihilate the walkers
// this proyector is sigma_x in ising
// =================================================
function Tc = ProjecMov(idx,N)
  Tc = eye(N^2,N^2);
  if idx == 1 then
     w1 = N;
     w2 = 1;
  else
     w1 = idx;
     w2 = idx-1;
  end

  ww = PosToIdWalker(w1,w2,N);
  Tc(ww,ww)  = 0 ;
  ww = PosToIdWalker(w2,w1,N);
  Tc(ww,ww)  = 0 ;
end
function K =  KProy(K,idx,N);
  if idx == 1 then
     w1 = N;
     w2 = 1;
  else
     w1 = idx;
     w2 = idx-1;
  end
  ww = PosToIdWalker(w1,w2,N);
  K(:,ww) = 0;
  K(ww,:) = 0;
  ww = PosToIdWalker(w2,w1,N);
  K(:,ww) = 0;
  K(ww,:) = 0;
end



// =================================================
// All combinations of two walkers position
// =================================================
function [w1,w2] = TwowalkersIndex(N);

  w = [1:N]';
 
  w1 = kron(w,ones(1:N)');
  w2 = kron(ones(1:N)',w);
end




// =================================================
// Selector of initial state
// kState:
// 0 : distance between walkers equal to N/2
// 1 : distance between walkers equal to 3N/8
// 2 : distance between walkers equal to N/4
// 3 : distance between walkers equal to N/8
// 4 : random distances
// 5 : distance between walkers equal to N/3
// 6 : initial state from Ising needs a clasical
//     simulation with 40k realization and
//     10 montecarlo  steps
// 7 : initila state with de fit from Ising
//     using the distribution of the distances
// =================================================
function  Istate =  InitialState(Hcase,N,kState)
   Istate = 0;
   if kState == 0 then;
      Istate = ketWW(N/2,N,N);
   elseif kState == 1 then;
      prob = modulo(N,8)/8;
      pos = int(N/8);
      Istate = (1-prob)*ketWW(N/2,pos,N);
      Istate = Istate + prob*ketWW(N/2,pos+1,N);
   elseif kState == 2 then;
      prob = modulo(N,4)/4;
      pos = int(N/4);
      Istate = (1-prob)*ketWW(N/2,pos,N);
      Istate = Istate + prob*ketWW(N/2,pos+1,N);
   elseif kState == 3 then;
      prob = modulo(N,8/3)/(8/3);
      pos = int(3*N/8);
      Istate = (1-prob)*ketWW(N/2,pos,N);
      Istate = Istate + prob*ketWW(N/2,pos+1,N);
   elseif kState == 4 then;
      for j = 1:N;
         for k = 1:N;
	       if j ~= k then
	          Istate =  Istate + ketWW(j,k,N);
	       end
         end
      end
      Istate = Istate/(N^2-N);
   elseif kState == 5 then;
      prob = modulo(N,6)/(6);
      pos = int(N/6);
      Istate = (1-prob)*ketWW(N/2,pos,N);
      Istate = Istate + prob*ketWW(N/2,pos+1,N);
   elseif kState == 6 then;
      fdir = "../../unravel_ndm/data/PD/MIC00_"+string(N)+"_"+string(N)+".000_40k_PD.dat"
      data = fscanfMat(fdir);
      dom = getDomainOfBasis(N);
      indx= find(dom==2);
      c = allwalks2dom(indx,data(2:N^2-N+1,10)./sum(data(2:N^2-N+1,10)),N);

      for j=1:size(c,1);
        w1 = c(j,1)+N/2; w2 =  modulo(c(j,2)+N-1,N)+1;
        Istate = Istate +  c(j,3)*ketWW(w1,w2,N);
      end;
   elseif kState == 7 then;
      a = -1.279318e-03;
      b = 2.216863e-02;
      c = -9.996421e-03;
      for j=1:N/2
          p = abs((a*(j*(18/N))^2 +b*(j*(18/N))+c)*18/N);
	  if j<N/2 then;
	     p = 2*p;
	  end
       	  Istate = Istate + p*ketWW(j,N,N);
      end
      Istate = Istate./sum(Istate);
   else
     disp("Error en kState")
     exit
   end

   if Hcase ~= "C" then
     Istate = diag(Istate);
   end

end

function strg = kStateName(kState)
  if kState == 0 then;
     strg = "";     
  elseif kState == 1 then;
     strg = "3N8";  
  elseif kState == 2 then;
     strg = "N4";
  elseif kState == 3 then;
     strg = "N8";
  elseif kState == 4 then;
     strg = "allPos";
  elseif kState == 5 then;
     strg = "N3";
  elseif kState == 6 then;
     strg = "Is";
  elseif kState == 7 then;
     strg = "Isdist"
  else
     disp("Error en kState")
     exit
  end
end



function F = DFTM(N)
    F = zeros(N, N);

    for k = 0:N-1
        for n = 0:N-1
            F(k+1, n+1) = exp(-%i*2*%pi*k*n/ N); 
        end
    end

endfunction

