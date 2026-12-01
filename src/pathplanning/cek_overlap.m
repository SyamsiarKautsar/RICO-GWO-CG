function statuscoll = cek_overlap(x1, y1, x2, y2, s1, s2)
    % Rectangle 1 properties (bottom-left corner and dimensions)
    %x1 = 3; % X-coordinate of the bottom-left corner
    %y1 = 6; % Y-coordinate of the bottom-left corner
    if s1 == 1
        w1 = 1.1; % Width
        h1 = 1.1; % Height
        ovrw1 = 0.55;
        ovrh1 = 0.55;
    elseif s1 == 3
        w1 = 2.1;
        h1 = 1.1;
        ovrw1 = 1.05;
        ovrh1 = 0.55;
    else
        w1 = 2.1;
        h1 = 2.1;
        ovrw1 = 1.05;
        ovrh1 = 1.05;
    end
    if s2 == 1
        w2 = 1.1; % Width
        h2 = 1.1; % Height
        ovrw2 = 0.55;
        ovrh2 = 0.55;
    elseif s2 == 3
        w2 = 2.1;
        h2 = 1.1;
        ovrw2 = 1.05;
        ovrh2 = 0.55;
    else
        w2 = 2.1;
        h2 = 2.1;
        ovrw2 = 1.05;
        ovrh2 = 1.05;
    end
    
    % Rectangle 2 properties (bottom-left corner and dimensions)
    %x2 = 4; % X-coordinate of the bottom-left corner
    %y2 = 5; % Y-coordinate of the bottom-left corner
    % w2 = 1; % Width
    % h2 = 1; % Height
    % w2 = 1; % Width
    % h2 = 1; % Height

    % Calculate the coordinates of the intersection (if any)
    x_overlap_start = max(x1-ovrw1, x2-ovrw2); % X-coordinate of the left edge of overlap
    y_overlap_start = max(y1-ovrh1, y2-ovrh2); % Y-coordinate of the bottom edge of overlap
    x_overlap_end = min(x1-ovrw1 + w1, x2-ovrw2 + w2); % X-coordinate of the right edge of overlap
    y_overlap_end = min(y1-ovrh1 + h1, y2-ovrh2 + h2); % Y-coordinate of the top edge of overlap
    
    % Calculate overlap width and height
    overlap_width = x_overlap_end - x_overlap_start;
    overlap_height = y_overlap_end - y_overlap_start;
    %disp([overlap_height, overlap_height])
    % Check if there is overlap (both dimensions must be positive)
    if overlap_width >= 0 && overlap_height >= 0
        %overlap_area = overlap_width * overlap_height;
        %disp(['The rectangles overlap with an area of: ', num2str(overlap_area)]);
        statuscoll = 1;
    else
        statuscoll = 0;
        %disp('The rectangles do not overlap.');
    end

end