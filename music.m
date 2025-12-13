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