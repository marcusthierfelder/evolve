package grhd

import (
	"math"

	"github.com/marcusthierfelder/evolve/nr/bssn"
	"github.com/marcusthierfelder/evolve/nr/grid"
)

// adm is the ADM 3-metric at a point.
type adm struct {
	g, gu [6]float64 // γ_ij, γ^ij (symmetric storage xx,xy,xz,yy,yz,zz)
	sqrtg float64    // √γ
}

// admFrom computes the ADM metric from χ and γ̃_ij.
func admFrom(chi float64, gt *[6]float64) (m adm) {
	xx, xy, xz, yy, yz, zz := gt[0], gt[1], gt[2], gt[3], gt[4], gt[5]
	det := xx*(yy*zz-yz*yz) - xy*(xy*zz-yz*xz) + xz*(xy*yz-yy*xz)
	oodet := 1 / det
	inv := [6]float64{
		(yy*zz - yz*yz) * oodet, (xz*yz - xy*zz) * oodet, (xy*yz - xz*yy) * oodet,
		(xx*zz - xz*xz) * oodet, (xy*xz - xx*yz) * oodet,
		(xx*yy - xy*xy) * oodet,
	}
	for c := 0; c < 6; c++ {
		m.g[c] = gt[c] / chi
		m.gu[c] = inv[c] * chi
	}
	m.sqrtg = math.Sqrt(det / (chi * chi * chi))
	return m
}

// admAt returns the ADM metric at storage index p.
func admAt(metric grid.State, p int) adm {
	var gt [6]float64
	for c := 0; c < 6; c++ {
		gt[c] = metric[bssn.IGxx+c][p]
	}
	return admFrom(metric[bssn.IChi][p], &gt)
}

// lower returns v_i = γ_ij v^j.
func lower(g *[6]float64, v *[3]float64) (w [3]float64) {
	w[0] = g[0]*v[0] + g[1]*v[1] + g[2]*v[2]
	w[1] = g[1]*v[0] + g[3]*v[1] + g[4]*v[2]
	w[2] = g[2]*v[0] + g[4]*v[1] + g[5]*v[2]
	return
}
