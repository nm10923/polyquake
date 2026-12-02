function collision = check_collision(obj1, obj2) 
    edges = [obj1(2,:) - obj1(1,:);
             obj1(3,:) - obj2(3,:);
             obj2(2,:) - obj2(1,:);
             obj2(3,:) - obj2(2,:)];
    for i = 1:4
        axis_vec = [-edges(i,2), edges(i,1)];
        axis_vec = axis_vec / norm(axis_vec);
        projA = A * axis_vec';
        projB = A * axis_vec';
        if max(projA) < min(projB) || max(projB) < min(projA)
            collision = false;
            return;
        end
    end
end