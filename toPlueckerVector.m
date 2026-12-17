function l = toPlueckerVector(L) 
%Return the Pluecker Vector representation of the Line L in 3D
%

if iscell(L)
    l = zeros(6,length(L));
    for i=1:length(L)
        l(1:6,i) = toPlueckerVector(L{i});
    end
elseif size(L,1) == 4 && size(L,2)==4
    l = squeeze([L(1,4,:);L(2,4,:);L(3,4,:);L(2,3,:);L(3,1,:);L(1,2,:)]);
elseif size(L,1) == 3
    %We're dealing with image plane lines...
    x1 = ones(4,size(L,2)); 
    x1(3,:)=0; %set z==0
    x2 = ones(4,size(L,2)); 
    x2(3,:)=0; %set z==0

    if size(L,2)>1
        i = L(2,:)~=0; %Vertical lines 
        x1(1,i) = -1;
        x1(2,i) = -(-L(1,i)+L(3,i))./L(2,i);
        x2(1,i) = 1;
        x2(2,i) = -(L(1,i)+L(3,i))./L(2,i);

        i = L(1,:)~=0; %Horizontal Lines 
        x1(2,i) = -1;
        x1(1,i) = -(-L(2,i)+L(3,i))./L(1,i);
        x2(2,i) = 1;
        x2(1,i) = -(L(2,i)+L(3,i))./L(1,i);

        i = L(1,:)==0 & L(2,:)==0; %Lines at infinity
        x1(1,i) = 1;
        x1(2:3,i) = 0;
        x2(1:3,i) = 0;
        x2(4,i) = 1;
    else
        i = 1;
        if L(2)~=0; %Vertical lines 
            x1(1,i) = -1;
            x1(2,i) = -(-L(1,i)+L(3,i))./L(2,i);
            x2(1,i) = 1;
            x2(2,i) = -(L(1,i)+L(3,i))./L(2,i);
        end
        if L(1)~=0; %Horizontal Lines 
            x1(2,i) = -1;
            x1(1,i) = -(-L(2,i)+L(3,i))./L(1,i);
            x2(2,i) = 1;
            x2(1,i) = -(L(2,i)+L(3,i))./L(1,i);
        end
        if L(1)==0 && L(2)==0; %Lines at infinity
            x1([1 4],i) = 1;
            x1(2:3,i) = 0;
            x2(1:3,i) = 0;
            x2(4,i) = 1;
        end
    end
    
    l = toPlueckerVector(lineFromPoints(x1,x2));
elseif size(L,1) == 6
    l = L;
else
    error('L must be 3 (2D), 6 (3D) 0r 16 (3D) elements');
end