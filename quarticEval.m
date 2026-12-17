function a = quarticEval(x,A,B)
% Evaluate the quartic function
% a(i) = x(:,i)'*A*x(:,i)*x(:,i)'*B*x(:,i);

a = zeros(1,size(x,2));
for i = 1:size(x,2)
    a(i) = x(:,i)'*A*x(:,i)*x(:,i)'*B*x(:,i);
end