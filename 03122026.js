// ============================================================================
// Side-by-Side Anisotropy Alignment with Dice Overlap (Sub-Pixel Precision)
// ============================================================================

// --- User-Configurable Parameters ---
patchRadius  = 30;         // 61x61 px window
searchRadius = 25;         // Maximum expected shift in pixels
interpMethod = "Bilinear"; // Required for sub-pixel shifts

if (nImages == 0) exit("No image open.");

origTitle = getTitle();
getDimensions(width, height, channels, slices, frames);
halfW = floor(width / 2);

leftTitle  = "Left_Parallel_" + origTitle;
rightTitle = "Right_Perpendicular_" + origTitle;

// 1. Split the side-by-side image
selectWindow(origTitle);
makeRectangle(0, 0, halfW, height);
run("Duplicate...", "title=[" + leftTitle + "]");

selectWindow(origTitle);
makeRectangle(halfW, 0, halfW, height);
run("Duplicate...", "title=[" + rightTitle + "]");

selectWindow(leftTitle);
if (bitDepth() == 24) run("8-bit");

selectWindow(rightTitle);
if (bitDepth() == 24) run("8-bit");

// 2. Select a reference location in the left image
selectWindow(leftTitle);
setTool("point");
waitForUser("Select Reference Center",
    "Click near the CENTER of a cluster of vesicles in the LEFT image,\n" +
    "then click OK.");

if (selectionType() != 10) exit("No point selected.");
getSelectionCoordinates(xCoords, yCoords);
x1 = round(xCoords[0]);
y1 = round(yCoords[0]);

margin = patchRadius + searchRadius + 1;
if (x1 < margin || x1 >= halfW - margin ||
    y1 < margin || y1 >= height - margin) {
    exit("Selected point is too close to the edge (need " +
        margin + " px margin).");
}

// 3. Extract the template patch from the left image
patchSize = 2 * patchRadius + 1;
nPixels = patchSize * patchSize;
template = newArray(nPixels);
sumT = 0;

idx = 0;
for (py = -patchRadius; py <= patchRadius; py++) {
    for (px = -patchRadius; px <= patchRadius; px++) {
        val = getPixel(x1 + px, y1 + py);
        template[idx] = val;
        sumT += val;
        idx++;
    }
}

meanT = sumT / nPixels;
denomT = 0;

for (i = 0; i < nPixels; i++) {
    template[i] -= meanT;
    denomT += template[i] * template[i];
}

if (denomT == 0) exit("Selected region has zero contrast.");

// Compute normalized cross-correlation at (cx, cy) in the right image.
function calcNCC(cx, cy) {
    sumC = 0;

    for (py = -patchRadius; py <= patchRadius; py++) {
        for (px = -patchRadius; px <= patchRadius; px++) {
            sumC += getPixel(cx + px, cy + py);
        }
    }

    meanC = sumC / nPixels;
    num = 0;
    denomC = 0;
    idx = 0;

    for (py = -patchRadius; py <= patchRadius; py++) {
        for (px = -patchRadius; px <= patchRadius; px++) {
            diffC = getPixel(cx + px, cy + py) - meanC;
            num += template[idx] * diffC;
            denomC += diffC * diffC;
            idx++;
        }
    }

    if (denomC == 0) return -2.0;
    return num / sqrt(denomT * denomC);
}

// 4. Search for the best integer-pixel position
selectWindow(rightTitle);
setBatchMode(true);

bestScore = -2.0;
bestX = x1;
bestY = y1;
mapSize = 2 * searchRadius + 1;
correlationMap = newArray(mapSize * mapSize);

for (sy = -searchRadius; sy <= searchRadius; sy++) {
    for (sx = -searchRadius; sx <= searchRadius; sx++) {
        score = calcNCC(x1 + sx, y1 + sy);
        mapX = sx + searchRadius;
        mapY = sy + searchRadius;
        correlationMap[mapY * mapSize + mapX] = score;

        if (score > bestScore) {
            bestScore = score;
            bestX = x1 + sx;
            bestY = y1 + sy;
        }
    }
}

// 5. Refine the match to sub-pixel precision
sL = calcNCC(bestX - 1, bestY);
sR = calcNCC(bestX + 1, bestY);
sU = calcNCC(bestX, bestY - 1);
sD = calcNCC(bestX, bestY + 1);

denomX = sL - 2 * bestScore + sR;
denomY = sU - 2 * bestScore + sD;

subX = 0;
subY = 0;

if (denomX != 0) subX = 0.5 * (sL - sR) / denomX;
if (denomY != 0) subY = 0.5 * (sU - sD) / denomY;

if (subX > 0.5) subX = 0.5;
if (subX < -0.5) subX = -0.5;
if (subY > 0.5) subY = 0.5;
if (subY < -0.5) subY = -0.5;

finalBestX = bestX + subX;
finalBestY = bestY + subY;
dx = x1 - finalBestX;
dy = y1 - finalBestY;

setBatchMode(false);

// 6. Apply the sub-pixel translation
selectWindow(rightTitle);
run("Select None");
run("Translate...", "x=" + d2s(dx, 3) +
    " y=" + d2s(dy, 3) +
    " interpolation=" + interpMethod);

// 7. Calculate the Dice foreground-overlap percentage
setOption("BlackBackground", true);

selectWindow(leftTitle);
run("Duplicate...", "title=Left_Overlap_Mask");
leftMask = getTitle();
setAutoThreshold("Otsu dark");
run("Convert to Mask");
getStatistics(areaL, meanL);
leftPixels = areaL * meanL / 255;

selectWindow(rightTitle);
run("Duplicate...", "title=Right_Overlap_Mask");
rightMask = getTitle();
setAutoThreshold("Otsu dark");
run("Convert to Mask");
getStatistics(areaR, meanR);
rightPixels = areaR * meanR / 255;

run("Image Calculator...",
    "image1=[" + leftMask + "] operation=AND image2=[" +
    rightMask + "] create");

intersectionMask = getTitle();
getStatistics(areaI, meanI);
intersectionPixels = areaI * meanI / 255;

if (leftPixels + rightPixels > 0)
    overlapPercent = 200 * intersectionPixels /
        (leftPixels + rightPixels);
else
    overlapPercent = 0;

selectWindow(intersectionMask);
close();
selectWindow(leftMask);
close();
selectWindow(rightMask);
close();

// 8. Report alignment and overlap measurements
print("--- Sub-Pixel Alignment Results ---");
print("Applied shift (dx, dy): (" +
    d2s(dx, 3) + ", " + d2s(dy, 3) + ") px");
print("Correlation score:      " + d2s(bestScore, 4));
print("Dice overlap:           " + d2s(overlapPercent, 2) + "%");

// 9. Create the red/green composite
selectWindow(rightTitle);
run("Select None");
run("Green");

selectWindow(leftTitle);
run("Select None");
run("Red");

run("Merge Channels...",
    "c1=[" + leftTitle + "] c2=[" + rightTitle +
    "] create keep ignore");
Stack.setDisplayMode("composite");
rename("Aligned_Composite_" + origTitle);

// 10. Display the NCC correlation heatmap
newImage("NCC_Correlation_Heatmap", "32-bit black",
    mapSize, mapSize, 1);

for (mapY = 0; mapY < mapSize; mapY++) {
    for (mapX = 0; mapX < mapSize; mapX++) {
        setPixel(mapX, mapY,
            correlationMap[mapY * mapSize + mapX]);
    }
}

resetMinAndMax();
run("Fire");

peakX = bestX - x1 + searchRadius;
peakY = bestY - y1 + searchRadius;
makePoint(peakX, peakY);
