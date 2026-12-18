package bssn

// Indices of the evolved variables.
const (
	iChi = iota
	iGxx
	iGxy
	iGxz
	iGyy
	iGyz
	iGzz
	iK
	iAxx
	iAxy
	iAxz
	iAyy
	iAyz
	iAzz
	iGamx
	iGamy
	iGamz
	iAlpha
	iBetax
	iBetay
	iBetaz
	iBx
	iBy
	iBz
	nVarMax
)

// varNames are the output names (Bam conventions).
var varNames = [nVarMax]string{
	"bssn_chi",
	"bssn_gxx", "bssn_gxy", "bssn_gxz", "bssn_gyy", "bssn_gyz", "bssn_gzz",
	"bssn_K",
	"bssn_Axx", "bssn_Axy", "bssn_Axz", "bssn_Ayy", "bssn_Ayz", "bssn_Azz",
	"bssn_Gx", "bssn_Gy", "bssn_Gz",
	"alpha",
	"betax", "betay", "betaz",
	"Bx", "By", "Bz",
}

// parity[v][d] is the sign of variable v under reflection x_d -> -x_d.
var parity [nVarMax][3]float64

// asymptotic value (for the Sommerfeld condition)
var farValue [nVarMax]float64

func init() {
	for v := 0; v < nVarMax; v++ {
		parity[v] = [3]float64{1, 1, 1}
	}
	// symmetric tensors: component ij picks up a minus sign for each index
	// in the reflected direction
	tens := [6][2]int{{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}}
	for c, ij := range tens {
		for d := 0; d < 3; d++ {
			s := 1.0
			if ij[0] == d {
				s = -s
			}
			if ij[1] == d {
				s = -s
			}
			parity[iGxx+c][d] = s
			parity[iAxx+c][d] = s
		}
	}
	for c := 0; c < 3; c++ {
		for _, base := range []int{iGamx, iBetax, iBx} {
			parity[base+c][c] = -1
		}
	}
	farValue[iChi] = 1
	farValue[iGxx] = 1
	farValue[iGyy] = 1
	farValue[iGzz] = 1
	farValue[iAlpha] = 1
}

// sym6 maps (i,j) to the index of a symmetric 3x3 tensor component.
var sym6 = [3][3]int{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}}

// Exported indices of the BSSN variables (for matter systems).
const (
	IChi   = iChi
	IGxx   = iGxx // γ̃_ij: IGxx..IGxx+5 in the order xx,xy,xz,yy,yz,zz
	IK     = iK
	IAxx   = iAxx
	IGamx  = iGamx
	IAlpha = iAlpha
	IBetax = iBetax
	IBx    = iBx
)

// Sym6 maps (i,j) to the index of a symmetric 3x3 tensor component.
var Sym6 = sym6
