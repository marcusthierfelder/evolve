//go:build !darwin && !freebsd && !netbsd && !openbsd && !linux

package main

// isTerminal: unknown platform, never ask (use -start).
func isTerminal(uintptr) bool { return false }
