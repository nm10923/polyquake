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
        function obj = OBB(x,y,w,h,theta)
            obj.pos = [x,y];
            obj.width = w;
            obj.height = h;
            obj.angle = theta;
        end
        function V = get_vertices(obj)
            P = [ -obj.width / 2, -obj.height /2;
                  obj.width / 2, -obj.height / 2;
                  obj.width / 2, obj.height / 2;
                  -obj.width / 2, obj.height / 2];
            R = [cos(obj.angle), -sin(obj.angle);
                 sin(obj.angle), cos(obj.angle)];
            V = P * R' + obj.pos;
        end
        function draw(obj,ax) 
            V = obj.get_vertices();
            if isempty(obj.graphics_handle) || ~isgraphics(obj.graphics_handle)
                obj.graphics_handle = patch (ax, V(:,1), V(:,2), obj.color);
            else 
                obj.graphics_handle = V(:,1);
                obj.graphics_handle = V(:,2);
                obj.graphics_handle.FaceColor = obj.color;
            end
        end
        function move(obj,dx,dy)
            obj.pos = obj.pos + [dx,dy];
        end
        function rotate(obj,dtheta) 
            obj.angle = obj.angle + dtheta;
        end
        function result = collides_with(obj, obj2) 
            % separating axis theorem
            A = obj.get_vertices();
            B = obj2.get_vertices();
            result = check_collision(A,B);
        end
        function R = get_rotation_matrix(obj) 
            R = [cos(obj.angle), -sin(obj.angle);
                sin(obj.angle), cos(obj.angle)];
        end
    end
end