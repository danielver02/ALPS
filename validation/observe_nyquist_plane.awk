# Copied pre-B2 om_double_scan: bypass root/Bessel work only, preserve both
# coordinate loops and the legacy end-of-row reset arithmetic verbatim.
/^subroutine om_double_scan/ {active=1}
active && /     if \(scan\(1\)%type_s.ne.4\) then/ {print "     goto 881 ! coordinate-only observer";outer++}
active && /     if \(mod\(it,scan\(1\)%n_res\)==0\) then/ {print "881  continue";label++}
active && /        if \(scan\(2\)%type_s.ne.4\) then/ && !inner {
 print "        if(mod(it2,scan(2)%n_res)==0.and.proc0) &"
 print "          write(*,\047(a,2(1x,i0),2(1x,es25.16e3))\047) &"
 print "          \047B2_COORD\047,it/scan(1)%n_res+1,it2/scan(2)%n_res+1,kperp,kpar"
 print "        cycle ! coordinate-only observer"
 inner++
}
active && /call determine_nmax|call split_processes|call determine_bessel_array/ {print "! coordinate observer omits rebuilding";next}
{print}
/^end subroutine om_double_scan/ {active=0}
END {if(outer!=1 || label!=1 || inner!=1)exit 3}
