Attribute VB_Name = "Module1"
'
'    OPENPAVE.XLS - Test spreadsheet for libop.
'
'    The contents of this file are subject to the Academic Development
'    and Distribution License Version 1.0 (the "License"); you may not
'    use this file except in compliance with the License.  You should
'    have received a copy of the License with this file.  If you did not
'    then please contact whoever distributed this file too you, since
'    they may be in violation of the License, and this may affect your
'    rights under the License.
'
'    Software distributed under the License is distributed on an "AS IS"
'    basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
'    the License for the specific language governing rights and
'    limitations under the License.
'
'    The Original Code is OpenPave.org Core Libraries.
'
'    The Initial Developer of the Original Code is OpenPave.org.
'
'    Portions Copyright (C) 2006 OpenPave.org.
'
'    Contributor(s): Jeremy Lea <reg@openpave.org>.
'
' Purpose:
'    This spreadsheet is both a demonstration for Openpave.org software
'    and a testbed for libop.  It should provide full access to the inputs
'    and outputs of libop.
'
'    Each sheet has its own tables, called Layers, Loads and so on.  On
'    the first sheet those names belong to the workbook, and on the others
'    to the sheet, so Range("Layers") is always the table on the active
'    sheet.
'
' History:
'    2007/08/08 - Created by Jeremy Lea <reg@openpave.org>
'    2026/12/05 - Added the back-calculation sheets.
'
Option Explicit
Public Updating As Boolean, Calculating As Boolean
Public Cursor As String
#If Mac Then
#ElseIf Win32 Or Win64 Then
    Private Declare PtrSafe Function SetCurrentDirectoryA Lib "kernel32" (ByVal lpPathName As String) As Long
#End If
#If VBA7 Then
#If Mac Then
    Private Declare PtrSafe Function OP_LE_Calc Lib "libop.dylib" (ByVal Flags As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, Px As Double, Py As Double, Pz As Double, Pl As Long, Res As Double) As Long
#ElseIf Win64 Then
    Private Declare PtrSafe Function OP_LE_Calc Lib "libop64.dll" (ByVal Flags As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, Px As Double, Py As Double, Pz As Double, Pl As Long, Res As Double) As Long
#ElseIf Win32 Then
    Private Declare PtrSafe Function OP_LE_Calc Lib "libop.dll" Alias "_OP_LE_Calc@72" (ByVal Flags As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, Px As Double, Py As Double, Pz As Double, Pl As Long, Res As Double) As Long
#End If
#Else
#If Mac Then
#ElseIf Win32 Or Win64 Then
    Private Declare Function OP_LE_Calc Lib "libop.dll" Alias "_OP_LE_Calc@72" (ByVal Flags As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, Px As Double, Py As Double, Pz As Double, Pl As Long, Res As Double) As Long
#End If
#End If
#If VBA7 Then
#If Mac Then
    Private Declare PtrSafe Function OP_LE_BackCalc Lib "libop.dylib" (ByVal p As Double, _
        ByVal n As Double, ByVal t As Double, ByVal m As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, ByVal nd As Long, Px As Double, Py As Double, Dz As Double) As Long
#ElseIf Win64 Then
    Private Declare PtrSafe Function OP_LE_BackCalc Lib "libop64.dll" (ByVal p As Double, _
        ByVal n As Double, ByVal t As Double, ByVal m As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, ByVal nd As Long, Px As Double, Py As Double, Dz As Double) As Long
#ElseIf Win32 Then
    Private Declare PtrSafe Function OP_LE_BackCalc Lib "libop.dll" Alias "_OP_LE_BackCalc@92" (ByVal p As Double, _
        ByVal n As Double, ByVal t As Double, ByVal m As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, ByVal nd As Long, Px As Double, Py As Double, Dz As Double) As Long
#End If
#Else
#If Mac Then
#ElseIf Win32 Or Win64 Then
    Private Declare Function OP_LE_BackCalc Lib "libop.dll" Alias "_OP_LE_BackCalc@92" (ByVal p As Double, _
        ByVal n As Double, ByVal t As Double, ByVal m As Long, _
        ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
        ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
        ByVal np As Long, ByVal nd As Long, Px As Double, Py As Double, Dz As Double) As Long
#End If
#End If
Private Sub FindLibrary()
'
' The library is loaded from the folder holding the workbook.
'
#If Mac Then
    ChDir ActiveWorkbook.Path
#Else
    If Left$(ActiveWorkbook.Path, 1) = "\" Then
        SetCurrentDirectoryA ActiveWorkbook.Path
    Else
        ChDrive Left$(ActiveWorkbook.Path, 1)
        ChDir ActiveWorkbook.Path
    End If
#End If
End Sub
Private Sub Trouble(ByVal why As String)
'
' Explain that something unexpected went wrong.
'
    MsgBox "The calculation could not be done (" & why & ").", vbExclamation, "OpenPave"
End Sub
Private Sub NoLibrary(ByVal why As String)
'
' Explain that the library could not be found or called.
'
    MsgBox "The OpenPave library could not be used (" & why & ")." & vbCrLf & vbCrLf & _
        "libop.dll and libop64.dll (libop.dylib on a Mac) must be in the same " & _
        "folder as this workbook, and that must be a folder on this computer:" & _
        vbCrLf & ActiveWorkbook.Path, vbExclamation, "OpenPave"
End Sub
Private Function ReadLayers(Lh() As Double, LE() As Double, Lv() As Double, Lf() As Double) As Long
'
' Read the layer table into arrays for the DLL, and return the number of layers.
'
    Dim i As Integer, n As Long, r As Range

    Set r = Range("Layers")
    n = r.Rows.Count - 2
    ReDim Lh(1 To n) As Double
    ReDim LE(1 To n) As Double
    ReDim Lv(1 To n) As Double
    ReDim Lf(1 To n) As Double
    For i = 1 To n
        LE(i) = r.Cells(i + 1, 3) * 1000 ' Convert MPa to kPa.
        Lh(i) = r.Cells(i + 1, 2)
        Lv(i) = r.Cells(i + 1, 4)
        Lf(i) = r.Cells(i + 1, 5)
    Next i
    ReadLayers = n
End Function
Private Function ReadLoads(Ax() As Double, Ay() As Double, Al() As Double, Ap() As Double, Aa() As Double) As Long
'
' Read the load table into arrays for the DLL, and return the number of loads.
'
    Dim i As Integer, n As Long, r As Range

    Set r = Range("Loads")
    ' Any of the load, pressure and radius can be a formula of the other two,
    ' and the sheet is not being calculated automatically at this point.
    r.Calculate
    n = r.Rows.Count - 2
    ReDim Ax(1 To n) As Double
    ReDim Ay(1 To n) As Double
    ReDim Al(1 To n) As Double
    ReDim Ap(1 To n) As Double
    ReDim Aa(1 To n) As Double
    For i = 1 To n
        Ax(i) = r.Cells(i + 1, 2)
        Ay(i) = r.Cells(i + 1, 3)
        Ap(i) = r.Cells(i + 1, 5)
        Aa(i) = r.Cells(i + 1, 6)
        Al(i) = 0 ' Set to auto = r.Cells(i + 1, 4) * 1000000#
    Next i
    ReadLoads = n
End Function
Public Sub OPCalculate()
'
' Call the OpenPave.org DLL
'
    Dim nLayers As Long, nLoads As Long, nPoints As Long
    Dim m As Long, rv As Long
    Dim i As Integer, j As Integer
    Dim Lh() As Double, LE() As Double, Lv() As Double, Lf() As Double
    Dim Ax() As Double, Ay() As Double, Al() As Double, Ap() As Double, Aa() As Double
    Dim Px() As Double, Py() As Double, Pz() As Double, Pl() As Long
    Dim Result() As Double, r As Range, calc As Long

    calc = Application.Calculation
    On Error GoTo Failed
    FindLibrary
    On Error GoTo Unexpected

    Application.ScreenUpdating = False
    Application.Calculation = xlCalculationManual
    Calculating = True
    
    If (TestAll) Then
        Range(Range("Points").Cells(6, 2), Range("Points").Cells(Range("Points").Rows.Count, Range("Points").Columns.Count)) = Null
        GoTo Abort
    End If
    
    nLayers = ReadLayers(Lh, LE, Lv, Lf)
    nLoads = ReadLoads(Ax, Ay, Al, Ap, Aa)
    
    Set r = Range("Points")
    nPoints = r.Columns.Count - 2
    ReDim Px(1 To nPoints) As Double
    ReDim Py(1 To nPoints) As Double
    ReDim Pz(1 To nPoints) As Double
    ReDim Pl(1 To nPoints) As Long
    ReDim Result(1 To 27, 1 To nPoints) As Double
    For i = 1 To nPoints
        Px(i) = r.Cells(2, i + 1)
        Py(i) = r.Cells(3, i + 1)
        Pz(i) = r.Cells(4, i + 1)
        Pl(i) = r.Cells(5, i + 1)
    Next i
    
    Select Case Range("Options").Value
    Case 1: m = 255
    Case 2: m = 0
    Case 3: m = 1
    Case 4: m = 2
    Case 5: m = 3
    Case 6: m = 4
    End Select
    If (Range("Deflection")) Then
        m = m + 256
    End If
    
    On Error GoTo Failed
    rv = OP_LE_Calc(m, nLayers, Lh(1), LE(1), Lv(1), Lf(1), _
        nLoads, Ax(1), Ay(1), Al(1), Ap(1), Aa(1), _
        nPoints, Px(1), Py(1), Pz(1), Pl(1), Result(1, 1))
    On Error GoTo Unexpected
    ' A non-zero return means the calculation failed (the library will
    ' have said why if it knows), so there are no results to show.
    If rv <> 0 Then
        Range(r.Cells(6, 2), r.Cells(r.Rows.Count, r.Columns.Count)) = Null
        GoTo Abort
    End If
    
    ' Res will hold 27 values on return
    '  1- 6: sxx, syy, szz, sxy, sxz, syz
    '  7-12: sp1, sp2, sp3, ss1, ss2, ss3
    ' 13-15: dxx, dyy, dzz
    ' 16-21: exx, eyy, ezz, exy, exz, eyz
    ' 22-27: ep1, ep2, ep3, es1, es2, es3
    ' Note VB uses Fortan array storage (cols first).
    For i = 1 To nPoints
        r.Cells(6, i + 1) = Result(13, i)
        r.Cells(7, i + 1) = Result(14, i)
        r.Cells(8, i + 1) = Result(15, i)
        r.Cells(9, i + 1) = Result(1, i)
        r.Cells(10, i + 1) = Result(2, i)
        r.Cells(11, i + 1) = Result(3, i)
        r.Cells(12, i + 1) = Result(4, i)
        r.Cells(13, i + 1) = Result(5, i)
        r.Cells(14, i + 1) = Result(6, i)
        r.Cells(15, i + 1) = Result(16, i) * 1000000#
        r.Cells(16, i + 1) = Result(17, i) * 1000000#
        r.Cells(17, i + 1) = Result(18, i) * 1000000#
        r.Cells(18, i + 1) = Result(19, i) * 1000000#
        r.Cells(19, i + 1) = Result(20, i) * 1000000#
        r.Cells(20, i + 1) = Result(21, i) * 1000000#
        r.Cells(21, i + 1) = Result(7, i)
        r.Cells(22, i + 1) = Result(8, i)
        r.Cells(23, i + 1) = Result(9, i)
        r.Cells(24, i + 1) = Result(10, i)
        r.Cells(25, i + 1) = Result(11, i)
        r.Cells(26, i + 1) = Result(12, i)
        r.Cells(27, i + 1) = Result(22, i) * 1000000#
        r.Cells(28, i + 1) = Result(23, i) * 1000000#
        r.Cells(29, i + 1) = Result(24, i) * 1000000#
        r.Cells(30, i + 1) = Result(25, i) * 1000000#
        r.Cells(31, i + 1) = Result(26, i) * 1000000#
        r.Cells(32, i + 1) = Result(27, i) * 1000000#
    Next i
    
Abort:
    ' Always leave Excel as it was found.
    On Error Resume Next
    Application.Calculation = calc
    Application.ScreenUpdating = True
    Calculating = False
    Exit Sub
Failed:
    NoLibrary Err.Description
    Resume Abort
Unexpected:
    Trouble Err.Description
    Resume Abort
End Sub
Public Function TestAll() As Boolean
    TestAll = False
    TestAll = TestAll Or TestLayers
    TestAll = TestAll Or TestLoads
    TestAll = TestAll Or TestPoints
End Function
Private Sub ConsolidateTable(ByVal n As String, ByVal cols As Integer)
'
'   Check the table called n and remove blank rows, then make sure there is one blank row left.
'   The first column numbers the rows, and the values to check are in columns 2 to cols.
'
    Dim i As Integer, j As Integer, k As Integer
    Dim void As Boolean, resized As Boolean
    Dim r As Range, v As Variant
        
    Set r = Range(n)
    resized = False
    ' Loop through marking the rows where all the values are empty by removing the layer
    ' number (in column 1).  If the last row is not empty, add a new row.
    For i = 2 To r.Rows.Count
        r.Cells(i, 1) = i - 1
        void = True
        For j = 2 To cols
            v = r.Cells(i, j).Value
            If IsError(v) Or Not IsNumeric(v) Then v = ""
            If (Trim(CStr(v)) <> "") Then
                void = False
            Else
                r.Cells(i, j) = ""
            End If
        Next j
        If (i = r.Rows.Count And Not void) Then
            Rows(r.Rows(i + 1).Row).Insert Shift:=xlDown
            SetTable n, Range(r.Cells(1, 1), r.Cells(i + 1, r.Columns.Count))
            Set r = Range(n)
            resized = True
            r.Cells(i + 1, 1) = Null
        ElseIf (void) Then
            r.Cells(i, 1) = Null
        End If
    Next i
    ' Now copy the data upwards if there are any empty rows.
    For i = 2 To r.Rows.Count - 1
        If (r.Cells(i, 1) = "") Then
            k = i + 1
            Do While (r.Cells(k, 1) = "" And k < r.Rows.Count)
                k = k + 1
            Loop
            If (k = r.Rows.Count) Then
                Exit For
            End If
            r.Cells(i, 1) = i - 1
            r.Cells(k, 1) = Null
            For j = 2 To cols
                r.Cells(i, j) = r.Cells(k, j)
            Next j
        End If
    Next i
    ' Now remove all empty rows except the last
    For i = r.Rows.Count - 1 To 2 Step -1
        If (r.Cells(i, 1) = "") Then
            Rows(r.Rows(i).Row).Delete Shift:=xlUp
            SetTable n, Range(r.Cells(1, 1), r.Cells(r.Rows.Count, r.Columns.Count))
            Set r = Range(n)
            resized = True
        End If
    Next i
    If (resized) Then
        'Range(r.Cells(1, 1), r.Cells(1, r.Columns.Count)).Style = "Heading"
        'Range(r.Cells(2, 1), r.Cells(r.Rows.Count, 1)).Style = "Counter"
        With r.Borders(xlEdgeLeft)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlEdgeTop)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlEdgeBottom)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlEdgeRight)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlInsideVertical)
            .LineStyle = xlContinuous
            .Weight = xlThin
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlInsideHorizontal)
            .LineStyle = xlContinuous
            .Weight = xlThin
            .ColorIndex = xlAutomatic
        End With
    End If
End Sub
Private Sub SetTable(ByVal n As String, ByVal r As Range)
'
'   Change the cells which the table called n covers.  A name which belongs
'   to the sheet hides one of the same name which belongs to the workbook.
'
    Dim nm As Name

    On Error Resume Next
    Set nm = ActiveSheet.Names(n)
    On Error GoTo 0
    If nm Is Nothing Then Set nm = ActiveWorkbook.Names(n)
    nm.RefersTo = "='" + ActiveSheet.Name + "'!" + r.Address
End Sub
Private Function TestLayers() As Boolean
'
'   Test the Layers to make sure they are valid.  Return True if they are not
'
    Dim i As Integer, r As Range
        
    ConsolidateTable "Layers", 5
    TestLayers = False
    Set r = Range("Layers")
    Range(r.Cells(2, 2), r.Cells(r.Rows.Count, r.Columns.Count)).Style = r.Cells(2, 2).Style
    If (r.Rows.Count <= 2) Then
        TestLayers = True: Exit Function
    End If
    For i = 2 To r.Rows.Count - 1
        If r.Cells(i, 2) = "" Or (r.Cells(i, 2) < 0#) Or (r.Cells(i, 2) = 0# And i < r.Rows.Count - 1) Then
            r.Cells(i, 2) = "": r.Cells(i, 2).Style = "Error": TestLayers = True
        End If
        If (r.Cells(i, 3) <= 0#) Then
            r.Cells(i, 3) = "": r.Cells(i, 3).Style = "Error": TestLayers = True
        End If
        If (r.Cells(i, 4) <= 0#) Or (r.Cells(i, 4) > 0.5) Then
            r.Cells(i, 4) = "": r.Cells(i, 4).Style = "Error": TestLayers = True
        End If
        If (r.Cells(i, 5) <= 0#) Or (r.Cells(i, 5) > 1#) Then
            r.Cells(i, 5) = "": r.Cells(i, 5).Style = "Error": TestLayers = True
        ElseIf (r.Cells(i, 5) < 1# And r.Cells(i, 2) = 0# And i = r.Rows.Count - 1) Then
            r.Cells(i, 5) = 1
        End If
    Next i
End Function
Private Function TestLoads() As Boolean
'
'   Test the theoretical pavement to make sure it is valid.
'
    Dim i As Integer, j As Integer, p1 As Integer, p2 As Integer, r As Range
    Dim s As String
        
    ConsolidateTable "Loads", 6
    TestLoads = False
    Set r = Range("Loads")
    s = r.Cells(2, 2).Style
    Range(r.Cells(2, 2), r.Cells(r.Rows.Count, 3)).Style = s
    If (r.Rows.Count <= 2) Then
        TestLoads = True: Exit Function
    End If
    For i = 2 To r.Rows.Count - 1
        If (r.Cells(i, 2) = "") Then
            r.Cells(i, 2).Style = "Error": TestLoads = True
        End If
        If (r.Cells(i, 3) = "") Then
            r.Cells(i, 3).Style = "Error": TestLoads = True
        End If
        If (r.Cells(i, 4) * r.Cells(i, 5) < 0#) Then
            r.Cells(i, 4) = "": r.Cells(i, 5) = ""
        End If
        If (r.Cells(i, 6) < 0#) Then
            r.Cells(i, 6) = ""
        End If
        For j = 4 To 6
            If (r.Cells(i, j) = "") Then
                r.Cells(i, j).Style = "Error"
            ElseIf (r.Cells(i, j).HasFormula) Then
                Select Case j:
                Case 4: p1 = 5: p2 = 6
                Case 5: p1 = 4: p2 = 6
                Case 6: p1 = 4: p2 = 5
                End Select
                If (r.Cells(i, p1) = "" Or r.Cells(i, p2) = "") Then
                    r.Cells(i, j) = "": r.Cells(i, j).Style = "Error"
                Else
                    r.Cells(i, j).Style = "Calculated"
                End If
            Else
                r.Cells(i, j).Style = s
            End If
        Next j
        If (r.Cells(i, 6).Style = s And r.Cells(i, 4).Style = s And r.Cells(i, 5).Style = s) Then
            If (Cursor = r.Cells(i, 6).Address) Then
                r.Cells(i, 4) = "": r.Cells(i, 4).Style = "Error"
            Else
                r.Cells(i, 6) = "": r.Cells(i, 6).Style = "Error"
            End If
        End If
        If (r.Cells(i, 6) = "" And r.Cells(i, 4).Style = s And r.Cells(i, 5).Style = s) Then
            r.Cells(i, 6).Formula = "=SQRT((" + r.Cells(i, 4).Address + "/" + r.Cells(i, 5).Address + ")/PI())*1000"
            r.Cells(i, 6).Style = "Calculated"
        End If
        If (r.Cells(i, 4) = "" And r.Cells(i, 5).Style = s And r.Cells(i, 6).Style = s) Then
            r.Cells(i, 4).Formula = "=" + r.Cells(i, 5).Address + "*PI()*(" + r.Cells(i, 6).Address + "/1000)^2"
            r.Cells(i, 4).Style = "Calculated"
        End If
        If (r.Cells(i, 5) = "" And r.Cells(i, 4).Style = s And r.Cells(i, 6).Style = s) Then
            r.Cells(i, 5).Formula = "=" + r.Cells(i, 4).Address + "/(PI()*(" + r.Cells(i, 6).Address + "/1000)^2)"
            r.Cells(i, 5).Style = "Calculated"
        End If
        If (r.Cells(i, 4) = "") Then
            r.Cells(i, 4).Style = "Error": TestLoads = True
        End If
        If (r.Cells(i, 5) = "") Then
            r.Cells(i, 5).Style = "Error": TestLoads = True
        End If
        If (r.Cells(i, 6) = "") Then
            r.Cells(i, 6).Style = "Error": TestLoads = True
        End If
    Next i
End Function
Private Sub ConsolidatePoints()
'
'   Check the layer table and remove blank rows, then make sure there is one blank row left.
'
    Dim i As Integer, j As Integer, k As Integer
    Dim void As Boolean, resized As Boolean
    Dim r As Range, v As Variant
        
    Set r = Range("Points")
    resized = False
    ' Loop through marking the rows where all the values are empty by removing the layer
    ' number (in column 1).  If the last row is not empty, add a new row.
NewData:
    For i = 2 To r.Columns.Count
        r.Cells(1, i) = i - 1
        void = True
        For j = 2 To 5
            v = r.Cells(j, i).Value
            If IsError(v) Or Not IsNumeric(v) Then v = ""
            If (Trim(CStr(v)) <> "") Then
                void = False
            Else
                r.Cells(j, i) = ""
            End If
        Next j
        If (i = r.Columns.Count And Not void) Then
            r.Columns(i + 1).Insert Shift:=xlShiftToRight
            ActiveWorkbook.Names("Points").RefersTo = "='" + ActiveSheet.Name + "'!" + _
                Range(r.Cells(1, 1), r.Cells(r.Rows.Count, i + 1)).Address
            Set r = Range("Points")
            resized = True
            If (r.Cells(2, i + 2) <> "" Or r.Cells(3, i + 2) <> "" _
             Or r.Cells(4, i + 2) <> "" Or r.Cells(5, i + 2) <> "") Then
                r.Cells(1, i + 1) = r.Cells(1, i) + 1
                Range(r.Cells(2, i + 1), r.Cells(5, i + 1)).Delete Shift:=xlShiftToLeft
                GoTo NewData
            Else
                r.Cells(1, i + 1) = Null
            End If
        ElseIf (void) Then
            r.Cells(1, i) = Null
        End If
    Next i
    ' Now copy the data lefts if there are any empty columns.
    For i = 2 To r.Columns.Count - 1
        If (r.Cells(1, i) = "") Then
            k = i + 1
            Do While (r.Cells(1, k) = "" And k < r.Columns.Count)
                k = k + 1
            Loop
            If (k = r.Columns.Count) Then
                Exit For
            End If
            r.Cells(1, i) = i - 1
            r.Cells(1, k) = Null
            For j = 2 To r.Rows.Count
                r.Cells(j, i) = r.Cells(j, k)
            Next j
        End If
    Next i
    ' Now remove all empty rows except the last
    For i = r.Columns.Count - 1 To 2 Step -1
        If (r.Cells(1, i) = "") Then
            r.Columns(i).Delete Shift:=xlShiftToLeft
            ActiveWorkbook.Names("Points").RefersTo = "='" + ActiveSheet.Name + "'!" + _
                Range(r.Cells(1, 1), r.Cells(r.Rows.Count, r.Columns.Count)).Address
            Set r = Range("Points")
            resized = True
        End If
    Next i
    If (resized) Then
        'Range(r.Cells(1, 1), r.Cells(r.Rows.Count, 1)).Style = "Heading"
        'Range(r.Cells(1, 2), r.Cells(1, r.Columns.Count)).Style = "Counter"
        'Range(r.Cells(5, 2), r.Cells(r.Rows.Count, r.Columns.Count)).Style = "Output"
        With r.Borders(xlEdgeLeft)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlEdgeTop)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlEdgeBottom)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlEdgeRight)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlInsideVertical)
            .LineStyle = xlContinuous
            .Weight = xlThin
            .ColorIndex = xlAutomatic
        End With
        With r.Borders(xlInsideHorizontal)
            .LineStyle = xlContinuous
            .Weight = xlThin
            .ColorIndex = xlAutomatic
        End With
        With Range(r.Cells(2, 2), r.Cells(5, r.Columns.Count)).Borders(xlEdgeTop)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
        With Range(r.Cells(2, 2), r.Cells(5, r.Columns.Count)).Borders(xlEdgeBottom)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
    End If
End Sub
Private Function TestPoints() As Boolean
'
'   Test the theoretical pavement to make sure it is valid.
'
    Dim i As Integer, j As Integer, h As Double, z As Double, r As Range
    Dim s As String
        
    ConsolidatePoints
    TestPoints = False
    Set r = Range("Points")
    s = r.Cells(2, 2).Style
    Range(r.Cells(2, 2), r.Cells(5, r.Columns.Count)).Style = s
    If (r.Columns.Count <= 2) Then
        TestPoints = True: Exit Function
    End If
    For i = 2 To Range("Layers").Rows.Count - 1
        If (Range("Layers").Cells(i, 2) = "" Or Range("Layers").Cells(i, 2).Style = "Error") Then
            TestPoints = True: Exit Function
        End If
    Next i
    For i = 2 To r.Columns.Count - 1
        If (r.Cells(5, i) <> "") Then
            If (CInt(r.Cells(5, i)) <> r.Cells(5, i)) Then
                r.Cells(5, i) = ""
            ElseIf (r.Cells(5, i) <= 0 Or r.Cells(5, i) > Range("Layers").Rows.Count - 2) Then
                r.Cells(5, i) = ""
            End If
        End If
        If (r.Cells(4, i) = "") Then
        ElseIf (r.Cells(4, i) <= 0) Then
            If (r.Cells(4, i) < -1) Then
                r.Cells(4, i) = ""
            ElseIf (r.Cells(4, i) < 0 And r.Cells(5, i) = "") Then
                r.Cells(4, i) = ""
            Else
                If (r.Cells(5, i) = "") Then
                    r.Cells(5, i) = 1
                End If
                z = 0
                For j = 2 To r.Cells(5, i) + 1
                    h = Range("Layers").Cells(j, 2)
                    If (r.Cells(5, i) = j - 1) Then
                        Exit For
                    End If
                    z = z + h
                Next j
                If (h = 0 And r.Cells(4, i) < 0) Then
                    r.Cells(4, i) = ""
                Else
                    r.Cells(4, i) = z + (-r.Cells(4, i)) * h
                End If
            End If
        Else
Redo:
            z = 0
            For j = 2 To Range("Layers").Rows.Count
                If (j = Range("Layers").Rows.Count) Then
                    r.Cells(4, i) = "": Exit For
                End If
                h = Range("Layers").Cells(j, 2)
                If (r.Cells(5, i) <> "" And r.Cells(5, i) = j - 1) Then
                    If (r.Cells(4, i) < z Or (h > 0 And r.Cells(4, i) > (z + h))) Then
                        r.Cells(5, i) = "": GoTo Redo
                    End If
                    Exit For
                ElseIf (r.Cells(5, i) = "" And r.Cells(4, i) >= z _
                 And (h = 0 Or r.Cells(4, i) < (z + h))) Then
                    r.Cells(5, i) = j - 1
                    Exit For
                End If
                z = z + h
            Next j
        End If
        For j = 2 To 5
            If (r.Cells(j, i) = "") Then
                r.Cells(j, i).Style = "Error": TestPoints = True
            Else
                r.Cells(j, i).Style = s
            End If
        Next j
    Next i
End Function

Public Sub OPBackcalculate()
'
' Find the layer moduli which best reproduce the measured deflection bowl.
'
    BowlCalculate True
End Sub
Public Sub OPManual()
'
' Compare the deflection bowl for the layers as they are with the measured one.
'
    BowlCalculate False
End Sub
Private Sub BowlCalculate(ByVal Fit As Boolean)
'
' Call the OpenPave.org DLL for the deflection bowl on the active sheet.  If
' Fit is set the moduli in the layer table are only where the search starts,
' and they are replaced with the moduli which it finds.
'
    Dim nLayers As Long, nLoads As Long, nPoints As Long
    Dim rv As Long, i As Integer, bad As Boolean
    Dim Lh() As Double, LE() As Double, Lv() As Double, Lf() As Double
    Dim Ax() As Double, Ay() As Double, Al() As Double, Ap() As Double, Aa() As Double
    Dim Px() As Double, Py() As Double, Pz() As Double, Pl() As Long, Dz() As Double
    Dim Result() As Double, r As Range, s As Range
    Dim d As Double, sum As Double, calc As Long

    calc = Application.Calculation
    On Error GoTo Failed
    FindLibrary
    On Error GoTo Unexpected

    Application.ScreenUpdating = False
    Application.Calculation = xlCalculationManual
    Calculating = True

    bad = TestLayers
    bad = TestLoads Or bad
    bad = TestBowl Or bad
    If Fit Then bad = TestSettings Or bad
    ' The total error is in the row below the table.
    Set r = Range("Bowl")
    Range(r.Cells(2, 4), r.Cells(r.Rows.Count, 5)) = Null
    r.Cells(r.Rows.Count + 1, 5) = Null
    ' Whether the search converged is in the row below the settings.
    If Fit Then
        Set s = Range("Settings")
        s.Cells(s.Rows.Count + 1, 1) = Null
        s.Cells(s.Rows.Count + 1, 1).Style = r.Cells(2, 4).Style
    End If
    If bad Then GoTo Abort

    nLayers = ReadLayers(Lh, LE, Lv, Lf)
    nLoads = ReadLoads(Ax, Ay, Al, Ap, Aa)

    ' The bowl is measured on the surface, along the X axis.
    nPoints = r.Rows.Count - 2
    ReDim Px(1 To nPoints) As Double
    ReDim Py(1 To nPoints) As Double
    ReDim Pz(1 To nPoints) As Double
    ReDim Pl(1 To nPoints) As Long
    ReDim Dz(1 To nPoints) As Double
    ReDim Result(1 To 27, 1 To nPoints) As Double
    For i = 1 To nPoints
        Px(i) = r.Cells(i + 1, 2)
        Py(i) = 0
        Pz(i) = 0
        Pl(i) = 1
        Dz(i) = r.Cells(i + 1, 3)
    Next i

    If Fit Then
        Set s = Range("Settings")
        On Error GoTo Failed
        rv = OP_LE_BackCalc(CDbl(s.Cells(1, 1)), CDbl(s.Cells(2, 1)), CDbl(s.Cells(3, 1)), _
            CLng(s.Cells(4, 1)), nLayers, Lh(1), LE(1), Lv(1), Lf(1), _
            nLoads, Ax(1), Ay(1), Al(1), Ap(1), Aa(1), _
            nPoints, 1, Px(1), Py(1), Dz(1))
        On Error GoTo Unexpected
        ' A negative return means that it failed (the library will have said
        ' why if it knows), so the moduli are left as they were.  Otherwise
        ' the moduli are the best that the search found, and the return says
        ' whether it converged.
        If rv < 0 Then GoTo Abort
        If rv > 0 Then
            s.Cells(s.Rows.Count + 1, 1) = "Converged"
        Else
            s.Cells(s.Rows.Count + 1, 1) = "Not converged"
            s.Cells(s.Rows.Count + 1, 1).Style = "Error"
        End If
        Set s = Range("Layers")
        For i = 1 To nLayers
            s.Cells(i + 1, 3) = Round(LE(i) / 1000, 1) ' Convert kPa to MPa.
            LE(i) = s.Cells(i + 1, 3) * 1000
        Next i
    End If

    ' 256 asks for the vertical deflections only.
    On Error GoTo Failed
    rv = OP_LE_Calc(256, nLayers, Lh(1), LE(1), Lv(1), Lf(1), _
        nLoads, Ax(1), Ay(1), Al(1), Ap(1), Aa(1), _
        nPoints, Px(1), Py(1), Pz(1), Pl(1), Result(1, 1))
    On Error GoTo Unexpected
    If rv <> 0 Then GoTo Abort

    sum = 0
    For i = 1 To nPoints
        d = Dz(i) - Result(15, i)
        r.Cells(i + 1, 4) = Result(15, i)
        r.Cells(i + 1, 5) = d
        sum = sum + d * d
    Next i
    r.Cells(r.Rows.Count + 1, 5) = Sqr(sum)

Abort:
    ' Always leave Excel as it was found.
    On Error Resume Next
    Application.Calculation = calc
    Application.ScreenUpdating = True
    Calculating = False
    Exit Sub
Failed:
    NoLibrary Err.Description
    Resume Abort
Unexpected:
    Trouble Err.Description
    Resume Abort
End Sub
Private Function TestBowl() As Boolean
'
'   Test the deflection bowl to make sure it is valid.  Return True if it is not.
'
    Dim i As Integer, j As Integer, r As Range
    Dim s As String

    ConsolidateTable "Bowl", 3
    TestBowl = False
    Set r = Range("Bowl")
    ' The blank row at the end always has the style for an input.
    s = r.Cells(r.Rows.Count, 2).Style
    Range(r.Cells(2, 2), r.Cells(r.Rows.Count, 3)).Style = s
    If (r.Rows.Count <= 2) Then
        TestBowl = True: Exit Function
    End If
    For i = 2 To r.Rows.Count - 1
        For j = 2 To 3
            If (r.Cells(i, j) = "") Then
                r.Cells(i, j).Style = "Error": TestBowl = True
            End If
        Next j
    Next i
End Function
Private Function TestSettings() As Boolean
'
'   Test the controls for the back-calculation (the precision, the noise, the
'   tolerance and the maximum number of iterations).  Return True if they are
'   not valid.
'
    Dim i As Integer, r As Range, v As Variant
    Dim s As String, ok As Boolean

    TestSettings = False
    s = Range("Bowl").Cells(Range("Bowl").Rows.Count, 2).Style
    Set r = Range("Settings")
    For i = 1 To 4
        v = r.Cells(i, 1).Value
        ok = False
        If Not IsError(v) Then
            If Not IsEmpty(v) And IsNumeric(v) Then ok = True
        End If
        If ok Then
            Select Case i
            Case 1, 2: ok = (v >= 0)
            Case 4: ok = (v > 2 And v <= 1000 And v = Int(v))
            End Select
        End If
        If ok Then
            r.Cells(i, 1).Style = s
        Else
            r.Cells(i, 1).Style = "Error": TestSettings = True
        End If
    Next i
End Function
Public Sub OPSnapshot()
'
'   Keep a copy of the layers and the deflection bowl as they are now, below
'   everything else on the sheet, to compare with later attempts.
'
    Dim l As Range, b As Range, c As Range
    Dim top As Long, n As Long, grey As Long

    On Error GoTo Unexpected
    Set l = Range("Layers")
    Set b = Range("Bowl")
    Updating = True
    Application.ScreenUpdating = False
    ' Start two rows below the last row with anything in it.
    top = ActiveSheet.Cells.Find(What:="*", After:=ActiveSheet.Cells(1, 1), LookIn:=xlFormulas, _
        SearchOrder:=xlByRows, SearchDirection:=xlPrevious).Row
    If (top < b.Row + b.Rows.Count) Then top = b.Row + b.Rows.Count
    n = Application.WorksheetFunction.CountIf(ActiveSheet.Columns(l.Column), "Snapshot*") + 1
    grey = b.Cells(2, 4).Interior.Color
    top = top + 2
    With ActiveSheet.Cells(top, l.Column)
        .Value = "Snapshot " & n
        .Font.Bold = True
        .Font.Color = l.Cells(1, 1).Font.Color
    End With
    ' The layers, without the blank row at the end.
    Set c = ActiveSheet.Cells(top + 1, l.Column)
    l.Resize(l.Rows.Count - 1).Copy
    c.PasteSpecial Paste:=xlPasteFormats
    c.PasteSpecial Paste:=xlPasteValues
    If (l.Rows.Count > 2) Then c.Offset(1, 1).Resize(l.Rows.Count - 2, l.Columns.Count - 1).Interior.Color = grey
    top = top + l.Rows.Count + 1
    ' The bowl, and then the total error from below its blank row.
    Set c = ActiveSheet.Cells(top, b.Column)
    b.Resize(b.Rows.Count - 1).Copy
    c.PasteSpecial Paste:=xlPasteFormats
    c.PasteSpecial Paste:=xlPasteValues
    If (b.Rows.Count > 2) Then c.Offset(1, 1).Resize(b.Rows.Count - 2, b.Columns.Count - 1).Interior.Color = grey
    b.Rows(b.Rows.Count + 1).Copy
    c.Offset(b.Rows.Count - 1).PasteSpecial Paste:=xlPasteFormats
    c.Offset(b.Rows.Count - 1).PasteSpecial Paste:=xlPasteValues
    l.Cells(2, 3).Select
Abort:
    On Error Resume Next
    Application.CutCopyMode = False
    Application.ScreenUpdating = True
    Updating = False
    Exit Sub
Unexpected:
    Trouble Err.Description
    Resume Abort
End Sub




