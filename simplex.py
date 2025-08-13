from math import *
from random import *
import numpy as np

permList = list(range(256))

GRAD = [(1, 1), (1, -1), (-1, 1), (-1, -1), (1, 0), (-1, 0), (0 ,1), (0, -1)]

shuffle(permList)

RES = 1

LENGTH = 500
HEIGH = 500

seuil = 0

#F = (sqrt(3.0)-1.0) / 2.0
#G = (1.0 - (1.0 / sqrt(3.0))) / 3.0

F = 0.5 * (sqrt(3.0)-1.0)
G = (3.0 - sqrt(3.0)) / 6.0

hmap = [[0 for _ in range(LENGTH)] for _ in range(HEIGH)]
small_hmap = [[0 for _ in range(ceil(LENGTH/RES) + 1)] for _ in range(ceil(HEIGH/RES) + 1)]


def mapValue(rangeA, rangeB, value):
    return floor(value / rangeA * rangeB)


def noise(x, y):

    #skew
    s = (x + y) * F

    xs = x + s
    ys = y + s

    i = floor(xs) #
    j = floor(ys) # This is the square in the simplices grid

    #unskew
    t = (i +  j) * G
    
    xf = i - t #
    yf = j - t # Top Left coordinate of the cell

    xp0 = x - xf #
    yp0 = y - yf # Coordinate of the point in cell 

    if xp0 > yp0:
        ioffset = 1
        joffset = 0

    else:
        ioffset = 0
        joffset = 1

    xp1 = xp0 - ioffset + G
    yp1 = yp0 - joffset + G

    xp2 = xp0 - 1 + 2 * G
    yp2 = yp0 - 1 + 2 * G

    h = permList[(permList[j & 255] + i) & 255]

    gradIndex = h & 7

    grad0 = GRAD[gradIndex]

    h = permList[(permList[(j + joffset) & 255] + (i + ioffset)) & 255]

    gradIndex = h & 7

    grad1 = GRAD[gradIndex]

    h = permList[(permList[(j + 1) & 255] + (i + 1)) & 255]

    gradIndex = h & 7

    grad2 = GRAD[gradIndex]

    scal0 = xp0 * grad0[0] + yp0 * grad0[1]
    scal1 = xp1 * grad1[0] + yp1 * grad1[1]
    scal2 = xp2 * grad2[0] + yp2 * grad2[1]

    t0 = 0.5 - pow(xp0, 2) - pow(yp0, 2)

    if t0 < 0:
        contrib0 = 0
    else:
        contrib0 = pow(t0, 4) * scal0


    t1 = 0.5 - pow(xp1, 2) - pow(yp1, 2)

    if t1 < 0:
        contrib1 = 0
    else:
        contrib1 = pow(t1, 4) * scal1

    t2 = 0.5 - pow(xp2, 2) - pow(yp2, 2)

    if t2 < 0:
        contrib2 = 0
    else:
        contrib2 = pow(t2, 4) * scal2

    noise = 70.0 * (contrib0 + contrib1 + contrib2)

    return noise


numOctave = 2


for y in range(0, ceil(LENGTH / RES) + 1):
    for x in range(0, ceil(HEIGH / RES) + 1):
        total = 0
        amplitude = 1.0
        frequency = 0.05
        max_amplitude = 0
        for i in range(numOctave):
            total += amplitude * noise(x * frequency, y * frequency)
            max_amplitude += amplitude
            amplitude /= 4
            frequency *= 2

        
        small_hmap[x][y] = (total / max_amplitude + 1) * 127

for y in range (0, LENGTH):
    for x in range(0, HEIGH):

        xSmall = x/RES
        ySmall = y/RES

        x1 = floor(x/RES)
        x2 = x1 + 1
        y1 = floor(y/RES)
        y2 = y1 + 1

        r1 = small_hmap[x1][y1] * (1 - (xSmall - x1)) + small_hmap[x2][y1] * (1 - (x2 - xSmall))
        r2 = small_hmap[x1][y2] * (1 - (xSmall - x1)) + small_hmap[x2][y2] * (1 - (x2 - xSmall))

        p = r1 * (1 - (ySmall - y1)) + r2 * (1 - (y2 - ySmall))

        #hmap[x][y] = 255 if p > seuil else 0
        
        dpSeuil =  p / seuil if seuil > p else  (255 - p) / (255 - seuil)

        nSeuil = seuil /127 - 1

        value = (dpSeuil * nSeuil)  ** 0.5

        hmap[x][y] = (value + 1) * 127




    seuil = mapValue(LENGTH, 255, y)


#print(hmap)

with open("hmap.pgm", "w") as picFile:
    picFile.write("P2\n")
    picFile.write(str(LENGTH) + " "  + str(HEIGH) + "\n")
    picFile.write("255\n")

    for y in range(0, LENGTH):
        for x in range(0, HEIGH):
            picFile.write(str(hmap[x][y]))

            picFile.write(" ")
        
        picFile.write("\n")









