//
// We apply the Semiquantum extension to states with only two domain walls
// assuming, the domain walls will never meet
// We use the element_op function from SemiIsing_v2.sce

// Identify states with only two domain walls (assume number of spins is a 
// multiple of 4. The initial state should look like this:
//
//   0 0 1 1 1 1 0 0  =^=  |1+ (4+8+16+32)>  =^=  |i,j> = |4,2> 
//
//  j: position of the domain wall (dw) to the right : j = j_right; 
//  i: size of the domain betweem the left and right dw : j_left = i + j
//
// For our analysis, we choose a basis { |i,j> }, which meets the following
// conditions:
//               1. there are exactly two domains
//               2. the j_left >= n/2 and j_right <= n/2

 function idx = cfindex(i,j)
   printf(" |%d,%d>  :  ",i,j);
   idx = 1;
   for j2 = j+i:n-1
     printf(" %d",0);
   end
   for i2 = 0:i-1
     printf(" %d",1);
     j2 = j+i2;
     idx = idx + 2^j2;
   end
   for j2 = 1:j
     printf(" %d",0);
   end
   printf("  :  %d\n", idx);
 endfunction


 function [dw,cfi] = basis_map(n)
   a = 0;
   for j = 0:n/2
     for jr = n/2:n
       i = jr - j;
       if (i > 0) & (i < n) then
         a= a+1;
         dw(a,1) = j;
         dw(a,2) = i;
         cfi(a) = cfindex(i,j);
       end
     end
   end
 endfunction


 n = 8;   // number of spins
 N = 2^n;  // Number of configurations

 rho = zeros(N,N);

 [dw,cfi] = basis_map(n);

