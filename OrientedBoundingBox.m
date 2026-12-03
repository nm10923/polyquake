classdef OrientedBoundingBox < handle 
    % oriented bounding box handled w/ collisions + mass 4 physics stuff
    properties 
        pos
        width
        height
        angle
        color = 'b'
    end
    properties (Access = private)
        graphics_handle
    end

    methods 
        function obj = OrientedBoundingBox(x,y,w,h,theta)
            obj.pos = [x,y];
            obj.width = w;
            obj.height = h;
            obj.angle = theta;
        end
        function V = get_vertices(obj)
            w = obj.width / 2;
            h = obj.height / 2;
            P = [-w, -h;
                w, -h;
                w,  h;
                -w,  h];
            R = obj.get_rotation_matrix();
            V = P * R' + obj.pos;
        end
        function draw(obj,ax) 
            V = obj.get_vertices();
            if isempty(obj.graphics_handle) || ~isgraphics(obj.graphics_handle)
                obj.graphics_handle = patch (ax, V(:,1), V(:,2), obj.color);
            else 
                obj.graphics_handle.XData = V(:,1);
                obj.graphics_handle.YData = V(:,2);
                obj.graphics_handle.FaceColor = obj.color;
            end
        end
        function move(obj,dx,dy)
            obj.pos = obj.pos + [dx,dy];
        end
        function rotate(obj,dtheta) 
            obj.angle = obj.angle + dtheta;
        end
        function R = get_rotation_matrix(obj) 
            R = [cos(obj.angle), -sin(obj.angle);
                sin(obj.angle), cos(obj.angle)];
        end
        function [result, normal, depth, axis_idx] = collides_with(obj, obj2) 
            % separating axis theorem
            RA = obj.get_rotation_matrix();
            RB = obj2.get_rotation_matrix();
            axes = [RA, RB];
            hA = [obj.width; obj.height] / 2;
            hB = [obj2.width; obj2.height] / 2;
            d = obj2.pos - obj.pos; 
            result = true;
            depth = inf;
            normal = [0,0];
            axis_idx = 0;
            for i = 1:4
                n = axes(:,i);
                distance = abs(d*n);
                rA = hA' * abs(RA' * n);
                rB = hB' * abs(RB' * n);
                overlap = rA + rB - distance;
                if overlap < 0 
                    result = false;
                    depth = 0;
                    normal = [0,0];
                    axis_idx = 0;
                    return;
                end
                if overlap < depth
                    depth = overlap;
                    normal = n';
                    axis_idx = i;
                end
            end
            if dot(d,normal) < 0
                normal = -normal;
            end
        end
    end
end