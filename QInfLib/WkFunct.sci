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


//===================================================
// calcula varianza del camiante prob es la matriz
// formada por los vectores de probabilidad
// donde donde cada columna es la prob para un tiempo
//===================================================
function [x,m1,var] = variancewalker(prob)
  
    [nx,nt] = size(prob);
    x(1:nx) = [-nx/2+1:nx/2];
    t = sum(prob,1);
    for k=1:nt;
    	prob(:,k) = (1/t(k)).*prob(:,k);
    end
    m1 = x*prob;
    m2 = x.^2*prob;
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
  a = sqrt(1-pnm);
  b = sqrt(2*pnm-1);
  if Nc == "H" then
     op = [1 1 ; 1 -1]./sqrt(2);
  elseif Nc == "S" then
     op = [1 -1; 1 1]./sqrt(2);
  else;
     disp("Error en operdor H o S")
     //quit();
     break;
  end

  for k = 1:2:N;
     k1(k:k+1,k:k+1) = op;
  end

  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k2(1,1) = op(2,2);
  k2(N,N) = op(1,1);
  k2(N,1) = op(1,2);
  k2(1,N) = op(2,1);
  k1 = k1*a;
  k2 = k2*a;
  k3 = k3*b
end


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
// Indice del vector de estado diferente de cero
// para dos camiantes
// =================================================
function  [id] = PosToIdWalker(w1,w2,N)
   id = (w1 - 1)*N+w2;
end

// =================================================
// Matriz de trnsicion de  un camiante perezoso 
// =================================================
function  T =  TmatLazzyW(Pnm,Pm,N)
    T =  diag(ones(1,N)*Pnm)+diag(ones(1,N-1)*Pm,1) +diag(ones(1,N-1)*Pm,-1);
    T(N,1) = Pm;
    T(1,N) = Pm;
end 

// =================================================
// Proyecto que elimina los caminates que estan en
// la misma posicion
// =================================================
function Tc = TmatColision(N)
  Tc = eye(N^2,N^2);
  for w1=1:N
      ww = PosToIdWalker(w1,w1,N);
      Tc(ww,ww)  = 0 ;  
  end
end


