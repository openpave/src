VERSION 1.0 CLASS
BEGIN
  MultiUse = -1  'True
END
Attribute VB_Name = "BC"
Attribute VB_GlobalNameSpace = False
Attribute VB_Creatable = False
Attribute VB_PredeclaredId = True
Attribute VB_Exposed = True
Option Explicit
Private Sub Worksheet_Change(ByVal Target As Range)
'
'   This subroutine takes care of ensuring that all of the values in
'   the spreadsheet are correct.  Set Updating=True to prevent
'   automatic updates or checking.
'
    Dim calc As Long

    If Updating Or Calculating Then Exit Sub
    calc = Application.Calculation
    On Error GoTo Failed
    Cursor = Target.Address
    Application.ScreenUpdating = False
    Application.Calculation = xlCalculationManual
    Updating = True
    If Not (Intersect(Range("Layers"), Target) Is Nothing) Then
        OPBackcalculate
    ElseIf Not (Intersect(Range("Loads"), Target) Is Nothing) Then
        OPBackcalculate
    ElseIf Not (Intersect(Range("Bowl"), Target) Is Nothing) Then
        OPBackcalculate
    ElseIf Not (Intersect(Range("Settings"), Target) Is Nothing) Then
        OPBackcalculate
    End If
Done:
    ' Always leave Excel as it was found.
    On Error Resume Next
    Application.Calculation = calc
    Application.ScreenUpdating = True
    Updating = False
    Calculating = False
    Exit Sub
Failed:
    MsgBox "The sheet could not be updated (" & Err.Description & ").", vbExclamation, "OpenPave"
    Resume Done
End Sub

