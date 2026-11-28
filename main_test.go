package main

import "testing"

func TestGlobalAlign(t *testing.T) {
	got := globalAlign("ACGT", "ACCT", 2, -1, -2)
	if got.Score != 5 || len(got.A) != 4 || len(got.B) != 4 {
		t.Fatalf("unexpected %+v", got)
	}
}
