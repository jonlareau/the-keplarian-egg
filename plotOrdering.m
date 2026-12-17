function k = plotOrdering(x)

% start at the minimum x point
k = [];
seen = false(1,size(x,2));
while any(~seen)
    i = find(~seen);
    r = x(:,i);

    if size(r,2) ==1
        % last one
        k(end+1) = i;
        seen(i) = true;
    elseif isempty(k)
        % use the first point to initialize
        k = i(1);
        seen(i(1)) = true;
    else
        % Find the closest point to the previous point
        last = x(:,k(end));
        d = sum((r - last).^2);
        j = find(d == min(d),1);
        k(end+1) = i(j);
        seen(i(j)) = true;
    end
end