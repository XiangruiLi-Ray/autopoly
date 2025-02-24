import numpy as np


def smooth(x, y, window):
    """
    Smooth y values by averaging neighboring points.
    """
    # Convert inputs to numpy arrays
    x = np.array(x)
    y = np.array(y)
    
    # Create output array
    y_smoothed = np.zeros_like(y)
    
    # Calculate padding size
    pad = window // 2
    
    # Pad the array to handle endpoints
    y_padded = np.pad(y, (pad, pad), mode='edge')
    
    # Apply sliding window
    for i in range(len(y)):
        start = i
        end = i + window
        y_smoothed[i] = np.mean(y_padded[start:end])
    
    return x, y_smoothed