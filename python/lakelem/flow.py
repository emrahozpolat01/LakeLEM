# Drainage area with D8 and D-infinity, in number of pixels.
# z is the DEM and basin is True inside the catchment.
# Pits and flat areas are treated as in TopoToolbox 2.

import heapq

import numpy as np

# steps to the 8 neighbors: up, down, left, right, then the 4 diagonals
dr = [-1, 1, 0, 0, -1, -1, 1, 1]
dc = [0, 0, -1, 1, -1, 1, -1, 1]
opposite = [1, 0, 3, 2, 7, 6, 5, 4]


def shift(z, k):
    # value of neighbor k for every pixel
    return np.roll(z, (-dr[k], -dc[k]), axis=(0, 1))


def flood(z, basin):
    # Flood the catchment from its edge, always the lowest pixel first.
    # order:  pixels in the order they are flooded
    # filled: DEM without pits
    # back:   direction the flood came from, -1 at the edge
    # (lists are much faster than arrays when going pixel by pixel)
    filled = z.tolist()
    todo = basin.tolist()
    back = np.full(z.shape, -1).tolist()
    order = []
    queue = []
    count = 0       # if the heights are equal, first come first served

    # start with the pixels at the edge
    edge = np.zeros(z.shape, bool)
    for k in range(8):
        edge = edge | (basin & ~shift(basin, k))
    for r, c in np.argwhere(edge).tolist():
        heapq.heappush(queue, (filled[r][c], count, r, c))
        todo[r][c] = False
        count += 1

    while queue:
        height, _, r, c = heapq.heappop(queue)
        order.append((r, c))
        for k in range(8):
            i = r + dr[k]
            j = c + dc[k]
            if todo[i][j]:
                todo[i][j] = False
                back[i][j] = opposite[k]
                heapq.heappush(queue, (filled[i][j], count, i, j))
                count += 1
                filled[i][j] = max(filled[i][j], filled[r][c])

    return order, np.array(filled), np.array(back)


def area_d8(z, basin):
    # add a row and a column on each side, so that every pixel has 8 neighbors
    z = np.pad(z, 1)
    basin = np.pad(basin, 1)

    order, filled, back = flood(z, basin)
    filled[~basin] = 1e9        # no flow to the outside

    # find the steepest neighbor
    steepest = np.zeros(z.shape)
    direction = np.full(z.shape, -1)
    for k in range(8):
        distance = np.sqrt(dr[k]**2 + dc[k]**2)
        slope = (filled - shift(filled, k)) / distance
        ind = basin & (slope > steepest)
        steepest[ind] = slope[ind]
        direction[ind] = k

    # no lower neighbor in filled pits and flat areas, go back along the flood
    flat = direction == -1
    direction[flat] = back[flat]

    # from top to bottom, add the area of each pixel to the next one
    area = basin.astype(float).tolist()
    direction = direction.tolist()
    for r, c in order[::-1]:
        k = direction[r][c]
        if k >= 0:
            area[r + dr[k]][c + dc[k]] += area[r][c]

    return np.array(area)[1:-1, 1:-1]


def area_dinf(z, basin):
    # Tarboton (1997). Pits are not filled and the outside is zero.
    z = np.pad(np.where(basin, z, 0), 1)
    basin = np.pad(basin, 1)
    order, filled, back = flood(z, basin)

    # the 8 triangles around a pixel, each with a straight and a diagonal neighbor
    straight = [0, 0, 1, 1, 2, 2, 3, 3]
    diagonal = [4, 5, 6, 7, 4, 6, 5, 7]

    # find the steepest triangle
    steepest = np.zeros(z.shape)
    direction = np.full(z.shape, -1)
    share = np.zeros(z.shape)       # part of the water to the diagonal neighbor
    for k in range(8):
        z1 = shift(z, straight[k])
        z2 = shift(z, diagonal[k])
        s1 = z - z1
        s2 = z1 - z2
        angle = np.arctan2(s2, s1)
        slope = np.sqrt(s1**2 + s2**2)

        # if the flow is outside of the triangle, take the closest side
        ind = angle < 0
        angle[ind] = 0
        slope[ind] = s1[ind]
        ind = angle > np.pi / 4
        angle[ind] = np.pi / 4
        slope[ind] = (z - z2)[ind] / np.sqrt(2)

        ind = basin & (slope > steepest)
        steepest[ind] = slope[ind]
        direction[ind] = k
        share[ind] = angle[ind] / (np.pi / 4)

    flat = (direction == -1) & (filled == z)    # flat areas, but not pits

    # sort the pixels from high to low
    order = np.array(order[::-1])
    height = z[order[:, 0], order[:, 1]]
    order = order[np.argsort(-height, kind="stable")].tolist()

    area = np.ones(z.shape).tolist()
    direction = direction.tolist()
    share = share.tolist()
    flat = flat.tolist()
    back = back.tolist()
    for r, c in order:
        a = area[r][c]
        if direction[r][c] >= 0:
            k1 = straight[direction[r][c]]
            k2 = diagonal[direction[r][c]]
            area[r + dr[k1]][c + dc[k1]] += a * (1 - share[r][c])
            area[r + dr[k2]][c + dc[k2]] += a * share[r][c]
        elif flat[r][c] and back[r][c] >= 0:
            k = back[r][c]
            area[r + dr[k]][c + dc[k]] += a

    return np.array(area)[1:-1, 1:-1]
