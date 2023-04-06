## written by Changgon Kim (Kyung Hee University, South Korea)

from astropy.io import fits
import math
import numpy as np

def readFitsImage(imageName):
    hdulist = fits.open(imageName)
    data =  hdulist[0].data
    hdulist.close()
    return data


def MakeInstance(data):
    size = data.shape
    pixel_interval = 0.01

    sed250 = "pixel250.txt"
    sed293 = "pixel293.txt"
    sed300 = "pixel300.txt"
    sed310 = "pixel310.txt"
    sed330 = "pixel330.txt"
    sed353 = "pixel353.txt"
    sed363 = "pixel363.txt"
    sed373 = "pixel373.txt"


    #line = "object 0 " + str(ra) + " " + str(dec) + " " + str(mag) + " ../CubeSed/" + sed + " 0 0 0 0 0 0 point none none" 
    #print(line)

    mag_data = PixvalToMag(data, size)
    ra_pos, dec_pos = IndexToPosition(data, size)

    line = []

    print(size[0])
    print(size[1])
    

    for i in range(size[0]):
            for j in range(size[1]):
                # Part for sharpening the effect by SED

                #Engine part
                if i >33 and i < 36 and j > 65 and j < 75:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-1.5) + " ../CubeSed/" + sed373 + " 0 0 0 0 0 0 point none none")

                elif i >31 and i < 38 and j > 62 and j < 65:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-1.0) + " ../CubeSed/" + sed363 + " 0 0 0 0 0 0 point none none")
                elif i >31 and i < 38 and j > 75 and j < 79:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-1.0) + " ../CubeSed/" + sed363 + " 0 0 0 0 0 0 point none none")
                elif i >30 and i < 33 and j > 64 and j < 76:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-1.0) + " ../CubeSed/" + sed363 + " 0 0 0 0 0 0 point none none")
                elif i >36 and i < 39 and j > 75 and j < 79:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-1.0) + " ../CubeSed/" + sed363 + " 0 0 0 0 0 0 point none none")
                elif i >26 and i < 44 and j > 57 and j < 62:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-0.5) + " ../CubeSed/" + sed353 + " 0 0 0 0 0 0 point none none")
                elif i >26 and i < 44 and j > 79 and j < 83:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-0.5) + " ../CubeSed/" + sed353 + " 0 0 0 0 0 0 point none none")
                elif i >26 and i < 30 and j > 56 and j < 82:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-0.5) + " ../CubeSed/" + sed353 + " 0 0 0 0 0 0 point none none")
                elif i >39 and i < 45 and j > 55 and j < 83:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-0.5) + " ../CubeSed/" + sed353 + " 0 0 0 0 0 0 point none none")
                else:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]-2.0) + " ../CubeSed/" + sed250 + " 0 0 0 0 0 0 point none none")

                """
                if data[i, j] > 54 and data[i, j] < 59:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed250 + " 0 0 0 0 0 0 point none none")
                elif data[i, j] > 125 and data[i, j] < 130:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed330 + " 0 0 0 0 0 0 point none none")
                else:                
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed310 + " 0 0 0 0 0 0 point none none")
                """
                

                
                """

                # The car number part
                elif i > 36 and i < 39 and j > 17 and j < 31:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed353 + " 0 0 0 0 0 0 point none none")
                
                #Tire part
                #elif i > 45 and i < 65 and j > 55 and j < 65:
                #    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed330 + " 0 0 0 0 0 0 point none none")

                #Other parts
                """

                """
                # Use only this for making the engine shape
                dataVal = data[i][j]
                
                if dataVal > 42 and dataVal < 84:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed250 + " 0 0 0 0 0 0 point none none")
                elif dataVal > 84 and dataVal < 127:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed293 + " 0 0 0 0 0 0 point none none")
                elif dataVal > 127 and dataVal < 149:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed300 + " 0 0 0 0 0 0 point none none")
                elif dataVal > 149 and dataVal < 170:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed310 + " 0 0 0 0 0 0 point none none")
                elif dataVal > 170 and dataVal < 191:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed330 + " 0 0 0 0 0 0 point none none")
                elif dataVal > 191 and dataVal < 213:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed353 + " 0 0 0 0 0 0 point none none")
                elif dataVal > 213 and dataVal < 234:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed293 + " 0 0 0 0 0 0 point none none")
                elif dataVal == 255:                    
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed293 + " 0 0 0 0 0 0 point none none")
                else:
                    line.append("object 0 " + str(ra_pos[i][j]) + " " + str(dec_pos[i][j]) + " " + str(mag_data[i][j]) + " ../CubeSed/" + sed373 + " 0 0 0 0 0 0 point none none")
                """

                

    return line

#convert DU(Digital Unit) to mag, DU is 1~255 scale
def PixvalToMag(Pixval, size):
    
    mag = np.zeros((size[0],size[1]))

    print(np.log10(4))

    for i in range(size[0]):
        for j in range(size[1]):
            if Pixval[i][j] > 0:
                mag[i,j] = float(21.0 + 2.5*np.log10(4.0/Pixval[i][j]))
            elif Pixval[i][j] == 0:
                mag[i,j] = 21.0 + 2.5*np.log10(4.0)

    return mag

#make a list of RA and Dec of the pixel position
def IndexToPosition(data, size):
    
    ra_start = -0.9
    dec_start = 0.2
    one_pix_interval = 0.01

    RA = np.zeros((size[0],size[1]))
    DEC = np.zeros((size[0],size[1]))

    for i in range(size[0]):
        for j in range(size[1]):
            DEC[i, j] = dec_start + one_pix_interval*j
            RA[i, j] = ra_start + one_pix_interval*i

    return RA, DEC

def SaveText(lines):
    f=open('Template', 'w')

    f.write("rightascension 0\n")
    f.write("declination 0\n")
    f.write("vistime 1\n")
    f.write("filter 4\n")
    

    for one_line in lines:
        f.write(one_line)
        f.write("\n")
    f.close()

    return

def main():
    imageName = 'Sample_Image_R_car.fit'
    #imageName = 'Sample_Image_B_car.fit'
    #imageName = 'Sample_Image_G_car.fit'
    
    PixelScale = 0.1
    
    data = readFitsImage(imageName)
    line = MakeInstance(data)
    SaveText(line)



if __name__=='__main__':
    main()
