classdef PhysicsObject < OrientedBoundingBox 
    properties 
        mass
        moment
        velocity 
        force 
        angular_velocity
        torque
        static
        elastic
        restitution
        friction
        shaketable
    end
    methods
        function obj = PhysicsObject(x,y,w,h,theta,m,vx,vy,ax,ay,omega,alpha,s,el,r,mu,st)
            obj = obj@OrientedBoundingBox(x,y,w,h,theta)
            obj.mass = m;
            obj.velocity = [vx, vy];
            obj.force = [ax, ay];
            obj.angular_velocity = omega;
            obj.torque = alpha;
            obj.static = s;
            obj.elastic = el;
            obj.restitution = r;
            obj.friction = mu;
            obj.shaketable = st;
            obj.moment = (1 / 12) * obj.mass * (obj.width + obj.height)^2;
        end
        function p = local_to_world(obj, local_pt) 
            R = get_rotation_matrix(obj);
            p = local_pt * R' + obj.pos;
        end
        function im = get_inverse_mass(obj)
            if obj.static
                im = 0;
            else
                im = 1 / obj.mass;
            end
        end
        function ii = get_inverse_inertia(obj)
            if obj.static
                ii = 0;
            else
                ii = 1 / obj.moment;
            end
        end
        function apply_force(obj, f, point) 
            if obj.static 
                return;
            end
            r = point - obj.pos;
            obj.force = obj.force + f;
            obj.torque = obj.torque + cross_2d(r,f); % determinant r(1)*f(2)-r(2)*f(1)
        end
        function apply_impulse(obj, j, pt)
            if obj.static
                return;
            end
            r = pt - obj.pos;
            obj.velocity = obj.velocity + j * obj.get_inverse_mass();
            obj.angular_velocity = obj.angular_velocity + cross_2d(r,j) * obj.get_inverse_inertia();
        end
        function v = pt_velocity(obj,pt)
            r = pt - obj.pos;
            v = obj.velocity + (obj.angular_velocity .* [-r(2), r(1)]);
        end
        function contact = get_contact_pt(obj, obj2, n)
            A = obj.get_vertices();
            B = obj2.get_vertices();
            polyA = polyshape(A(:,1), A(:,2));
            polyB = polyshape(B(:,1), B(:,1));
            intersection = intersect(polyA, polyB);
            if area(intersection) > 0
                [cx,cy] = centroid(intersection);
                contact = [cx, cy];
            else
                projA = A * n';
                projB = B * n';
                tol = 1e-8;
                pointsA = A(abs(projA - max(projA)) < tol, :);
                pointsB = B(abs(projB - min(projB)) < tol, :);
                contact = (mean(pointsA,1) + mean(pointsB,1)) / 2;        
            end
        end
        function [face, normal] = get_face(obj, direction)
            V = obj.get_vertices();
            R = obj.get_rotation_matrix();
            % Outward normals of the four edges
            normals = [-R(:,2)';
                R(:,1)';
                R(:,2)';
                -R(:,1)'];
            % Find the face most aligned with direction
            [~, idx] = max(normals * direction(:));
            next = mod(idx, 4) + 1;
            face = [V(idx,:);
                V(next,:)];
            normal = normals(idx,:);
        end
        function [contacts, depths] = get_contact_pts( obj, obj2, normal, axis_index)
            contacts = zeros(0, 2);
            depths = zeros(0, 1);
            % Select reference and incident bodies
            if axis_index <= 2
                reference = obj;
                incident = obj2;
                ref_normal = normal;
            else
                reference = obj2;
                incident = obj;
                ref_normal = -normal;
            end
            % Get reference face
            [ref_face, ref_normal] = ...
                reference.get_face(ref_normal);
            % Get opposing incident face
            inc_face = incident.get_face(-ref_normal);
            % Reference edge endpoints
            v1 = ref_face(1,:);
            v2 = ref_face(2,:);
            % Unit vector along reference edge
            tangent = v2 - v1;
            tangent = tangent / norm(tangent);
            % Clip against first side plane
            clipped = obj.clip_segment( ...
                inc_face, -tangent, -dot(tangent, v1));
            if isempty(clipped)
                return;
            end
            % Clip against second side plane
            clipped = obj.clip_segment( ...
                clipped, tangent, dot(tangent, v2));
            if isempty(clipped)
                return;
            end
            % Reference face plane
            ref_offset = dot(ref_normal, v1);
            % Signed separation from reference face
            separation = clipped * ref_normal' - ref_offset;
            % Keep penetrating or touching points
            valid = separation <= 1e-8;
            contacts = clipped(valid,:);
            depths = max(-separation(valid), 0);
            % Move contact points halfway through penetration
            contacts = contacts + 0.5 * depths .* ref_normal;
        end
        function resolve_contact(obj, obj2, normal, contact)
            invA = obj.get_inverse_mass();
            invB = obj2.get_inverse_mass();
            invIA = obj.get_inverse_inertia();
            invIB = obj2.get_inverse_inertia();
            rA = contact - obj.pos;
            rB = contact - obj2.pos;
            rv = obj2.pt_velocity(contact) ...
                - obj.pt_velocity(contact);
            vn = dot(rv, normal);
            if vn >= 0
                return;
            end
            e = min(obj.restitution, obj2.restitution);
            if abs(vn) < 0.5
                e = 0;
            end
            rnA = cross_2d(rA, normal);
            rnB = cross_2d(rB, normal);
            denominator = invA + invB ...
                + rnA^2 * invIA ...
                + rnB^2 * invIB;
            if denominator <= 0
                return;
            end
            j = -(1 + e) * vn / denominator;
            impulse = j * normal;
            obj.apply_impulse(-impulse, contact);
            obj2.apply_impulse(impulse, contact);
        end
        function resolve_collision(obj, obj2)
            [collision, normal, depth, axis_index] = ...
                obj.collides_with(obj2);
            if ~collision
                return;
            end
            invA = obj.get_inverse_mass();
            invB = obj2.get_inverse_mass();
            total_inv = invA + invB;
            if total_inv == 0
                return;
            end
            [contacts, ~] = obj.get_contact_pts( ...
                obj2, normal, axis_index);
            % Resolve each contact sequentially
            for k = 1:size(contacts, 1)
                obj.resolve_contact( ...
                    obj2, normal, contacts(k,:));
            end
            % Position correction (only once per pair)
            percent = 0.8;
            slop = 0.001;
            correction = percent * ...
                max(depth - slop, 0) * normal / total_inv;
            obj.pos = obj.pos - invA * correction;
            obj2.pos = obj2.pos + invB * correction;
        end
        function update(obj,dt)
            if obj.static 
                return
            end
            % forces
            obj.velocity = obj.velocity + (dt * (obj.force / obj.mass));
            obj.pos = obj.pos + (dt * obj.velocity);
            % torque
            obj.angular_velocity = obj.angular_velocity + (dt * (obj.torque / obj.mass));
            obj.angle = obj.angle + (dt * obj.angular_velocity);
        end
        % function on_collision(obj,obj2) <== legacy collision command
        %     if obj.elastic && obj2.elastic
        %         % conservation of linear momentum 
        %         v1f = (obj.velocity * ((obj.mass - obj2.mass) / (obj.mass + obj2.mass))) + ...
        %         (obj2.velocity * ((2 * obj2.mass) / (obj.mass + obj2.mass)));
        %         v2f = (obj.velocity * (( 2 * obj.mass ) / (obj.mass + obj2.mass))) + ...
        %         (obj2.velocity * ((obj2.mass - obj.mass) / (obj.mass + obj2.mass)));
        %         obj.velocity = v1f; obj2.velocity = v2f;
        %         % conservation of angular momentum
        %         omega1f = (obj.angular_velocity * ((obj.moment - obj2.moment) / (obj.moment + obj2.moment))) + ...
        %         (obj2.angular_velocity * ((2 * obj2.moment) / (obj.moment + obj2.moment)));
        %         omega2f = (obj.angular_velocity * (( 2 * obj.mass ) / (obj.mass + obj2.mass))) + ...
        %         (obj2.angular_velocity * ((obj2.mass - obj.mass) / (obj.mass + obj2.mass))); 
        %         obj.angular_velocity = omega1f; obj2.angular_velocity = omega2f; 
        %     elseif obj.elastic 
        %         vf = ((obj.mass * obj.velocity) + (obj2.mass + obj2.velocity)) / (obj.mass + obj2.mass);
        %         obj.velocity = vf;
        %         omegaf = ((obj.moment * obj.angular_velocity) + (obj2.moment+ obj2.angular_velocity)) / (obj.moment + obj2.moment);
        %         obj.angular_velocity = omegaf;
        %     elseif obj2.elastic
        %         vf = ((obj.mass * obj.velocity) + (obj2.mass + obj2.velocity)) / (obj.mass + obj2.mass);
        %         obj2.velocity = vf;
        %         omegaf = ((obj.moment * obj.angular_velocity) + (obj2.moment+ obj2.angular_velocity)) / (obj.moment + obj2.moment);
        %         obj2.angular_velocity = omegaf;
        %     else 
        %         return;
        %     end
        % end
    end
    methods (Static)
        function clipped = clip_segment(points, normal, offset)
            clipped = zeros(0, 2);
            if isempty(points)
                return;
            end
            % Signed distances from clipping plane
            d = points * normal(:) - offset;
            % Keep points inside the plane
            clipped = points(d <= 0, :);
            % Handle a single remaining point
            if size(points, 1) < 2
                return;
            end
            % If endpoints are on opposite sides
            if (d(1) < 0 && d(2) > 0) || ...
                    (d(1) > 0 && d(2) < 0)
                t = d(1) / (d(1) - d(2));
                intersection = points(1,:) + ...
                    t * (points(2,:) - points(1,:));
                clipped(end+1,:) = intersection;
            end
        end
    end
end