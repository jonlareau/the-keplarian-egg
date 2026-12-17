function L = toPlueckerMatrix(l) 
%Return the Pluecker Matrix representation of the line l
%

if size(l,1)==6
    L = zeros(4,4,size(l,2));
    for i = 1:size(l,2)
        L(:,:,i) = [    0,  l(6,i),  -l(5,i),  l(1,i);
              -l(6,i),     0,  l(4,i), l(2,i);
               l(5,i), -l(4,i),     0,  l(3,i);
              -l(1,i), -l(2,i), -l(3,i),     0 ];
    end
elseif size(l,3) == 3
    L = toPlueckerMatrix(toPlueckerVector(l));
elseif size(l,1)==4 && size(l,2)==4
    L = l;
else
    error('Incorrect size...');
end