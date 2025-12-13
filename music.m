function musicpseudospectrum = music(Y, M, theta, d, ...
    snapshots, delta, lambda, K)

    R = (Y * Y') / snapshots; % covariance matrix
    [eigenvectors, eigenvalues] = eig(R); 

    [~, i] = sort(diag(eigenvalues), 'descend');
    eigenvectors = eigenvectors(:, i);
    Vn = eigenvectors(:, K+1:end);
    
    Pmusic = zeros(length(theta), length(d));
    
    for i = 1:length(theta)
        for j = 1:length(d)
            a = responsearray(M, delta, lambda, theta(i), d(j));
            Pmusic(i, j) = 1 / (a' * (Vn * Vn') * a);
        end
    end
    
    Pmusic = abs(Pmusic) / max(abs(Pmusic(:))); 
    musicpseudospectrum = Pmusic;
end

function steeringvector = responsearray(M, delta, lambda, ...
    theta, d)
    theta_rad = deg2rad(theta); % Convert angle to radians
    k = 2 * pi / lambda; % Wavenumber
    m = (0:M-1)'; % Antenna index
    
    % near-field steering vector with enhanced curvature model
    phase_term = k * delta * (m - 1) * sin(theta_rad);
    curvature_term = -pi * (delta^2 / ...
        (lambda * d)) * cos(theta_rad)^2 * (m - 1).^2;

    amplitude_term = exp(-1j * k * (m - 1).^2 * delta^2 / ...
        (2 * d));

    steeringvector = amplitude_term .* exp(1j * ...
        (phase_term + curvature_term));
end
