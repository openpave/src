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
'    2026/12/13 - Added the DCP sheet.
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
#If VBA7 Then
#If Mac Then
    Private Declare PtrSafe Function OP_DCP_Calc Lib "libop.dylib" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Res As Double, Def As Double, Redef As Double) As Long
    Private Declare PtrSafe Function OP_DCP_Design Lib "libop.dylib" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal DesignTraffic As Double, _
        Res As Double, Lay As Double) As Long
    Private Declare PtrSafe Function OP_DCP_HTML Lib "libop.dylib" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Area As Byte, Road As Byte, ByVal Distance As Double, Position As Byte, TestDate As Byte, _
        ByVal Category As Long, ByVal BaseType As Long, ByVal Moisture As Long, _
        ByVal nm As Long, md As Double, mDN As Double, ByVal DesignTraffic As Double, _
        Buf As Byte, ByVal BufLen As Long) As Long
#ElseIf Win64 Then
    Private Declare PtrSafe Function OP_DCP_Calc Lib "libop64.dll" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Res As Double, Def As Double, Redef As Double) As Long
    Private Declare PtrSafe Function OP_DCP_Design Lib "libop64.dll" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal DesignTraffic As Double, _
        Res As Double, Lay As Double) As Long
    Private Declare PtrSafe Function OP_DCP_HTML Lib "libop64.dll" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Area As Byte, Road As Byte, ByVal Distance As Double, Position As Byte, TestDate As Byte, _
        ByVal Category As Long, ByVal BaseType As Long, ByVal Moisture As Long, _
        ByVal nm As Long, md As Double, mDN As Double, ByVal DesignTraffic As Double, _
        Buf As Byte, ByVal BufLen As Long) As Long
#ElseIf Win32 Then
    Private Declare PtrSafe Function OP_DCP_Calc Lib "libop.dll" Alias "_OP_DCP_Calc@32" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Res As Double, Def As Double, Redef As Double) As Long
    Private Declare PtrSafe Function OP_DCP_Design Lib "libop.dll" Alias "_OP_DCP_Design@28" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal DesignTraffic As Double, _
        Res As Double, Lay As Double) As Long
    Private Declare PtrSafe Function OP_DCP_HTML Lib "libop.dll" Alias "_OP_DCP_HTML@84" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Area As Byte, Road As Byte, ByVal Distance As Double, Position As Byte, TestDate As Byte, _
        ByVal Category As Long, ByVal BaseType As Long, ByVal Moisture As Long, _
        ByVal nm As Long, md As Double, mDN As Double, ByVal DesignTraffic As Double, _
        Buf As Byte, ByVal BufLen As Long) As Long
#End If
#Else
#If Mac Then
#ElseIf Win32 Or Win64 Then
    Private Declare Function OP_DCP_Calc Lib "libop.dll" Alias "_OP_DCP_Calc@32" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Res As Double, Def As Double, Redef As Double) As Long
    Private Declare Function OP_DCP_Design Lib "libop.dll" Alias "_OP_DCP_Design@28" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal DesignTraffic As Double, _
        Res As Double, Lay As Double) As Long
    Private Declare Function OP_DCP_HTML Lib "libop.dll" Alias "_OP_DCP_HTML@84" (ByVal np As Long, _
        Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
        Area As Byte, Road As Byte, ByVal Distance As Double, Position As Byte, TestDate As Byte, _
        ByVal Category As Long, ByVal BaseType As Long, ByVal Moisture As Long, _
        ByVal nm As Long, md As Double, mDN As Double, ByVal DesignTraffic As Double, _
        Buf As Byte, ByVal BufLen As Long) As Long
#End If
#End If
' The rows of the table of tests on the DCP sheet: the first of the results,
' of the DN of the user defined layers and of the redefined layers, then
' the distance (the first thing which is entered), the blows for each
' reading, and the reading before any blows.
Private Const DCP_OUT As Long = 2
Private Const DCP_DEF As Long = 6
Private Const DCP_REDEF As Long = 12
Private Const DCP_IN As Long = 24
Private Const DCP_BLOWS As Long = 27
Private Const DCP_ZERO As Long = 28
' The deepest that a test is analysed (mm), and the most layers.
Private Const DCP_DEPTH As Double = 800
Private Const DCP_LAYERS As Long = 6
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
Public Sub OPDCP()
'
' Analyse every dynamic cone penetrometer test on the active sheet.
'
    Dim cat As Long, base As Long, moist As Long, traffic As Double
    Dim nm As Long, md() As Double, mDN() As Double
    Dim nl As Long, Layers() As Double
    Dim np As Long, Blows() As Double, Depth() As Double
    Dim Res(1 To 3) As Double, Def() As Double, Redef() As Double
    Dim Chk(1 To 2) As Double, Lay(1 To 4, 1 To 5) As Double
    Dim r As Range, c As Long, i As Long, rv As Long, calc As Long

    calc = Application.Calculation
    On Error GoTo Failed
    FindLibrary
    On Error GoTo Unexpected

    Application.ScreenUpdating = False
    Application.Calculation = xlCalculationManual
    Calculating = True

    ' What describes the site and the expected pavement are only used by
    ' the report, apart from the design traffic, but are checked here so
    ' that they are marked as soon as they are entered.
    TestSite cat, base, moist, traffic
    nm = TestExpected(md, mDN)
    nl = TestDefined(Layers)
    ConsolidateTests
    Set r = Range("Tests")
    Range(r.Cells(DCP_OUT, 2), r.Cells(DCP_IN - 1, r.Columns.Count)).ClearContents
    For i = 1 To DCP_LAYERS
        If i <= nl Then
            r.Cells(DCP_DEF + i - 1, 1) = "DN to " & Layers(i) & " mm"
        Else
            r.Cells(DCP_DEF + i - 1, 1) = Null
        End If
    Next i
    ' The last column is always blank.
    For c = 2 To r.Columns.Count - 1
        np = ReadTest(r, c, Blows, Depth)
        If np > 0 And nl > 0 Then
            ReDim Def(1 To 6, 1 To nl) As Double
            ReDim Redef(1 To 6, 1 To nl) As Double
            On Error GoTo Failed
            rv = OP_DCP_Calc(np, Blows(1), Depth(1), nl, Layers(1), Res(1), Def(1, 1), Redef(1, 1))
            On Error GoTo Unexpected
            ' A negative return means that it failed, and the library will
            ' have said why.  Otherwise it is the number of redefined layers.
            If rv >= 0 Then
                For i = 1 To 3
                    r.Cells(DCP_OUT + i - 1, c) = Res(i)
                Next i
                For i = 1 To nl
                    r.Cells(DCP_DEF + i - 1, c) = Def(3, i)
                Next i
                For i = 1 To rv
                    r.Cells(DCP_REDEF + 2 * i - 2, c) = Redef(2, i)
                    r.Cells(DCP_REDEF + 2 * i - 1, c) = Redef(3, i)
                Next i
                If traffic > 0 Then
                    On Error GoTo Failed
                    rv = OP_DCP_Design(np, Blows(1), Depth(1), traffic, Chk(1), Lay(1, 1))
                    On Error GoTo Unexpected
                    ' This time it is the number of checks which failed.
                    If rv = 0 Then
                        r.Cells(DCP_OUT + 3, c) = "OK"
                    ElseIf rv > 0 Then
                        r.Cells(DCP_OUT + 3, c) = "Too weak"
                        r.Cells(DCP_OUT + 3, c).Style = "Error"
                        r.Cells(DCP_OUT + 3, c).HorizontalAlignment = xlRight
                    End If
                End If
            End If
        End If
    Next c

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
Public Sub OPDCPReport()
'
' Make the report on the test which holds the selected cell, and show it.
'
    Dim f As String

    On Error GoTo Unexpected
    f = DCPReportFile(ActiveCell.Column)
    If f = "" Then
        MsgBox "There is no report, because the test or what describes the site is not " & _
            "valid." & vbCrLf & vbCrLf & "The report is for the test which holds the " & _
            "selected cell, and it needs the category, the base and the moisture.", _
            vbExclamation, "OpenPave"
    Else
#If Mac Then
        ActiveWorkbook.FollowHyperlink f
#Else
        CreateObject("Shell.Application").ShellExecute f
#End If
    End If
    Exit Sub
Unexpected:
    Trouble Err.Description
End Sub
Public Function DCPReportFile(ByVal col As Long) As String
'
' Write the report on the test in a column of the active sheet as an HTML
' page beside the workbook, and return the name of the file.  It is the
' first test if that column has none, and nothing is written (and the name
' is empty) if the test or what describes the site is not valid.
'
    Dim cat As Long, base As Long, moist As Long, traffic As Double
    Dim nm As Long, md() As Double, mDN() As Double
    Dim nl As Long, Layers() As Double
    Dim np As Long, Blows() As Double, Depth() As Double
    Dim Area() As Byte, Road() As Byte, Pos() As Byte, Tested() As Byte, Buf() As Byte
    Dim r As Range, s As Range, c As Long, n As Long, h As Integer, calc As Long
    Dim bad As Boolean, dist As Double, v As Variant, f As String

    DCPReportFile = ""
    calc = Application.Calculation
    On Error GoTo Failed
    FindLibrary
    On Error GoTo Unexpected

    Application.ScreenUpdating = False
    Application.Calculation = xlCalculationManual
    Calculating = True

    bad = TestSite(cat, base, moist, traffic)
    nm = TestExpected(md, mDN)
    nl = TestDefined(Layers)
    ' These can be left out until there is a report.
    Set s = Range("Site")
    If cat < 0 Then s.Cells(3, 1).Style = "Error"
    If base < 0 Then s.Cells(4, 1).Style = "Error"
    If moist < 0 Then s.Cells(5, 1).Style = "Error"
    If cat < 0 Or base < 0 Or moist < 0 Or nm < 0 Or nl = 0 Then bad = True
    Set r = Range("Tests")
    c = col - r.Column + 1
    If c < 2 Or c >= r.Columns.Count Then c = 2
    If IsBlank(Range(r.Cells(DCP_IN, c), r.Cells(r.Rows.Count, c))) Then c = 2
    np = ReadTest(r, c, Blows, Depth)
    If bad Or np = 0 Then GoTo Abort

    Area = UTF8(CellText(s.Cells(1, 1)))
    Road = UTF8(CellText(s.Cells(2, 1)))
    Pos = UTF8(CellText(r.Cells(DCP_IN + 1, c)))
    v = r.Cells(DCP_IN + 2, c).Value
    If VarType(v) = vbDate Then
        Tested = UTF8(Format$(v, "yyyy-mm-dd"))
    Else
        Tested = UTF8(CellText(r.Cells(DCP_IN + 2, c)))
    End If
    dist = 0
    IsNumber r.Cells(DCP_IN, c), dist

    ' Ask how long the page is, and then for the page.
    ReDim Buf(0 To 0) As Byte
    On Error GoTo Failed
    n = OP_DCP_HTML(np, Blows(1), Depth(1), nl, Layers(1), Area(0), Road(0), dist, _
        Pos(0), Tested(0), cat, base, moist, nm, md(1), mDN(1), traffic, Buf(0), 0)
    On Error GoTo Unexpected
    If n <= 0 Then GoTo Abort
    ReDim Buf(0 To n) As Byte
    On Error GoTo Failed
    n = OP_DCP_HTML(np, Blows(1), Depth(1), nl, Layers(1), Area(0), Road(0), dist, _
        Pos(0), Tested(0), cat, base, moist, nm, md(1), mDN(1), traffic, Buf(0), n + 1)
    On Error GoTo Unexpected
    If n <= 0 Or n > UBound(Buf) Then GoTo Abort
    ReDim Preserve Buf(0 To n - 1) As Byte

    f = ActiveWorkbook.Path & Application.PathSeparator & SafeName("dcp-" & _
        CellText(s.Cells(2, 1)) & "-" & CellText(r.Cells(DCP_IN, c)) & "-" & _
        CellText(r.Cells(DCP_IN + 1, c))) & ".html"
    ' Writing to a file which is there does not shorten it.
    On Error Resume Next
    Kill f
    On Error GoTo Unexpected
    h = FreeFile
    Open f For Binary Access Write As #h
    Put #h, , Buf
    Close #h
    DCPReportFile = f

Abort:
    ' Always leave Excel as it was found.
    On Error Resume Next
    Application.Calculation = calc
    Application.ScreenUpdating = True
    Calculating = False
    Exit Function
Failed:
    NoLibrary Err.Description
    Resume Abort
Unexpected:
    Trouble Err.Description
    Resume Abort
End Function
Private Function IsBlank(ByVal r As Range) As Boolean
'
'   Whether there is nothing in any of the cells.
'
    IsBlank = (Application.WorksheetFunction.CountA(r) = 0)
End Function
Private Function IsNumber(ByVal c As Range, x As Double) As Boolean
'
'   Whether a cell holds a number, which is put in x if it does.
'
    Dim v As Variant

    v = c.Value
    IsNumber = (VarType(v) = vbDouble)
    If IsNumber Then x = v
End Function
Private Function CellText(ByVal c As Range) As String
'
'   What is in a cell, as text.
'
    Dim v As Variant

    v = c.Value
    If IsError(v) Or IsEmpty(v) Then
        CellText = ""
    Else
        CellText = Trim$(CStr(v))
    End If
End Function
Private Sub SetCell(ByVal c As Range, ByVal v As Variant)
'
'   Put a value in a cell, unless it is there already.
'
    Dim w As Variant

    w = c.Value
    If IsError(w) Or IsEmpty(w) Or VarType(w) <> VarType(v) Then
        c.Value = v
    ElseIf w <> v Then
        c.Value = v
    End If
End Sub
Private Function UTF8(ByVal s As String) As Byte()
'
'   Text as the library wants it: UTF-8, with a null at the end.
'
    Dim b() As Byte, i As Long, n As Long, c As Long, d As Long

    ReDim b(0 To 3 * Len(s)) As Byte
    n = 0
    i = 1
    Do While i <= Len(s)
        c = AscW(Mid$(s, i, 1)) And &HFFFF&
        ' Two surrogates are one character.
        If c >= &HD800& And c < &HDC00& And i < Len(s) Then
            d = AscW(Mid$(s, i + 1, 1)) And &HFFFF&
            If d >= &HDC00& And d < &HE000& Then
                c = &H10000 + (c - &HD800&) * &H400& + (d - &HDC00&)
                i = i + 1
            End If
        End If
        If c < &H80& Then
            b(n) = c
            n = n + 1
        ElseIf c < &H800& Then
            b(n) = &HC0& Or (c \ &H40&)
            b(n + 1) = &H80& Or (c And &H3F&)
            n = n + 2
        ElseIf c < &H10000 Then
            b(n) = &HE0& Or (c \ &H1000&)
            b(n + 1) = &H80& Or ((c \ &H40&) And &H3F&)
            b(n + 2) = &H80& Or (c And &H3F&)
            n = n + 3
        Else
            b(n) = &HF0& Or (c \ &H40000)
            b(n + 1) = &H80& Or ((c \ &H1000&) And &H3F&)
            b(n + 2) = &H80& Or ((c \ &H40&) And &H3F&)
            b(n + 3) = &H80& Or (c And &H3F&)
            n = n + 4
        End If
        i = i + 1
    Loop
    b(n) = 0
    UTF8 = b
End Function
Private Function SafeName(ByVal s As String) As String
'
'   A name for a file, from some text which could have anything in it.
'
    Dim i As Long, ch As String, t As String

    t = ""
    For i = 1 To Len(s)
        ch = Mid$(s, i, 1)
        If ch Like "[A-Za-z0-9.]" Then
            t = t & ch
        ElseIf Right$(t, 1) <> "-" Then
            t = t & "-"
        End If
    Next i
    Do While Right$(t, 1) = "-" Or Right$(t, 1) = "."
        t = Left$(t, Len(t) - 1)
    Loop
    SafeName = t
End Function
Private Function TestSite(cat As Long, base As Long, moist As Long, traffic As Double) As Boolean
'
'   Test what describes the site: the area, the road, the category (A, B
'   or C), the base (granular or cemented), the moisture (wet, moist,
'   optimum or dry) and the design traffic.  Only the first letter of the
'   middle three is needed, and they are -1 if they are blank.  The traffic
'   is zero if it is blank.  Return True if any of them is not valid.
'
    Dim r As Range, i As Long, k As Long, s As String
    Dim choices As Variant

    TestSite = False
    cat = -1: base = -1: moist = -1: traffic = 0
    Set r = Range("Site")
    r.Style = "Input"
    For i = 0 To 2
        s = UCase$(Left$(CellText(r.Cells(i + 3, 1)), 1))
        If s <> "" Then
            choices = Split(Array("A,B,C", "Granular,Cemented", "Wet,Moist,Optimum,Dry")(i), ",")
            For k = 0 To UBound(choices)
                If Left$(choices(k), 1) = s Then Exit For
            Next k
            If k > UBound(choices) Then
                r.Cells(i + 3, 1).Style = "Error": TestSite = True
            Else
                SetCell r.Cells(i + 3, 1), CStr(choices(k))
                Select Case i
                Case 0: cat = k
                Case 1: base = k
                Case 2: moist = k
                End Select
            End If
        End If
    Next i
    If Not IsBlank(r.Cells(6, 1)) Then
        ' The design catalogue stops at a million standard axles.
        If Not IsNumber(r.Cells(6, 1), traffic) Then traffic = 0
        If traffic <= 0 Or traffic > 1 Then
            traffic = 0
            r.Cells(6, 1).Style = "Error": TestSite = True
        End If
    End If
End Function
Private Function TestExpected(md() As Double, mDN() As Double) As Long
'
'   Test the expected pavement, which is the depth of the bottom of each
'   layer and its DN, and put it in order.  Return the number of layers,
'   which can be none, or -1 if it is not valid.
'
    Dim r As Range, i As Long, j As Long, n As Long, bad As Boolean
    Dim d As Double, s As Double

    Set r = Range("Expected")
    Range(r.Cells(2, 1), r.Cells(r.Rows.Count, 2)).Style = "Input"
    ReDim md(1 To r.Rows.Count) As Double
    ReDim mDN(1 To r.Rows.Count) As Double
    n = 0: bad = False
    For i = 2 To r.Rows.Count
        If Not IsBlank(r.Rows(i)) Then
            If Not IsNumber(r.Cells(i, 1), d) Then d = 0
            If Not IsNumber(r.Cells(i, 2), s) Then s = 0
            For j = 1 To n
                If md(j) = d Then d = 0
            Next j
            If d <= 0 Or d > DCP_DEPTH Then
                r.Cells(i, 1).Style = "Error": bad = True
            End If
            If s <= 0 Then
                r.Cells(i, 2).Style = "Error": bad = True
            End If
            ' Keep them in order of depth.
            j = n
            Do While j > 0
                If md(j) < d Then Exit Do
                md(j + 1) = md(j): mDN(j + 1) = mDN(j)
                j = j - 1
            Loop
            md(j + 1) = d: mDN(j + 1) = s
            n = n + 1
        End If
    Next i
    If bad Then
        TestExpected = -1: Exit Function
    End If
    For i = 2 To r.Rows.Count
        If i - 1 <= n Then
            SetCell r.Cells(i, 1), md(i - 1)
            SetCell r.Cells(i, 2), mDN(i - 1)
        ElseIf Not IsBlank(r.Rows(i)) Then
            r.Rows(i).ClearContents
        End If
    Next i
    TestExpected = n
End Function
Private Function TestDefined(Layers() As Double) As Long
'
'   Test the user defined layers, which are the depth of the bottom of
'   each, and put them in order.  The last is always the full depth.
'   Return the number of layers, or zero if they are not valid.
'
    Dim r As Range, i As Long, j As Long, n As Long, bad As Boolean
    Dim d As Double

    Set r = Range("Defined")
    Range(r.Cells(2, 1), r.Cells(r.Rows.Count, 1)).Style = "Input"
    ReDim Layers(1 To r.Rows.Count) As Double
    n = 0: bad = False
    For i = 2 To r.Rows.Count
        If Not IsBlank(r.Cells(i, 1)) Then
            If Not IsNumber(r.Cells(i, 1), d) Then d = 0
            If d <= 0 Or d > DCP_DEPTH Then
                r.Cells(i, 1).Style = "Error": bad = True
            End If
            ' Keep them in order, and only once each.
            For j = 1 To n
                If Layers(j) = d Then Exit For
            Next j
            If j > n Then
                j = n
                Do While j > 0
                    If Layers(j) < d Then Exit Do
                    Layers(j + 1) = Layers(j)
                    j = j - 1
                Loop
                Layers(j + 1) = d
                n = n + 1
            End If
        End If
    Next i
    If Not bad Then
        If n = 0 Then
            n = 1: Layers(1) = DCP_DEPTH
        ElseIf Layers(n) < DCP_DEPTH Then
            If n = r.Rows.Count - 1 Then
                ' There is no room for the full depth.
                r.Cells(r.Rows.Count, 1).Style = "Error": bad = True
            Else
                n = n + 1: Layers(n) = DCP_DEPTH
            End If
        End If
    End If
    If bad Then
        TestDefined = 0: Exit Function
    End If
    For i = 2 To r.Rows.Count
        If i - 1 <= n Then
            SetCell r.Cells(i, 1), Layers(i - 1)
        ElseIf Not IsBlank(r.Cells(i, 1)) Then
            r.Cells(i, 1).ClearContents
        End If
    Next i
    TestDefined = n
End Function
Private Sub ConsolidateTests()
'
'   Make the table of tests cover every test and every reading, with one
'   blank column and one blank row to grow into, and lay it out.  There is
'   a column for each test, and below the results in it are the distance,
'   the position, the date, the blows for each reading and the readings.
'
    Dim r As Range, d As Range, f As Range, v() As Variant
    Dim nr As Long, nc As Long, oldr As Long, oldc As Long, i As Long

    Set r = Range("Tests")
    oldr = r.Rows.Count: oldc = r.Columns.Count
    ' Anything below or to the right of the first distance is a test, so
    ' that readings can be pasted in.
    Set d = Range(r.Cells(DCP_IN, 2), ActiveSheet.Cells(ActiveSheet.Rows.Count, ActiveSheet.Columns.Count))
    nr = DCP_ZERO + 1: nc = 3
    Set f = d.Find(What:="*", After:=d.Cells(1, 1), LookIn:=xlFormulas, _
        SearchOrder:=xlByRows, SearchDirection:=xlPrevious)
    If Not f Is Nothing Then
        nr = f.Row - r.Row + 2
        Set f = d.Find(What:="*", After:=d.Cells(1, 1), LookIn:=xlFormulas, _
            SearchOrder:=xlByColumns, SearchDirection:=xlPrevious)
        nc = f.Column - r.Column + 2
    End If
    If nr < DCP_ZERO + 1 Then nr = DCP_ZERO + 1
    If nc < 3 Then nc = 3
    If nr <> oldr Or nc <> oldc Then
        ' Give back what is no longer needed, which will be blank apart
        ' from the numbers and the results.
        If oldr > nr Then ClearPage Range(r.Cells(nr + 1, 1), r.Cells(oldr, oldc))
        If oldc > nc Then ClearPage Range(r.Cells(1, nc + 1), r.Cells(oldr, oldc))
        SetTable "Tests", Range(r.Cells(1, 1), r.Cells(nr, nc))
        Set r = Range("Tests")
    End If

    ' Number the tests and the readings.
    ReDim v(1 To 1, 1 To nc - 1) As Variant
    For i = 1 To nc - 2
        v(1, i) = i
    Next i
    Range(r.Cells(1, 2), r.Cells(1, nc)).Value = v
    ReDim v(1 To nr - DCP_ZERO + 1, 1 To 1) As Variant
    For i = 0 To nr - DCP_ZERO
        v(i + 1, 1) = i
    Next i
    Range(r.Cells(DCP_ZERO, 1), r.Cells(nr, 1)).Value = v

    ' A style has a number format and an alignment as well.
    r.Rows(1).Style = "Heading"
    r.Columns(1).Style = "Heading"
    With Range(r.Cells(DCP_OUT, 2), r.Cells(DCP_IN - 1, nc))
        .Style = "Output"
        .NumberFormat = "0.00"
    End With
    Range(r.Cells(DCP_OUT, 2), r.Cells(DCP_OUT + 1, nc)).NumberFormat = "0.0"
    r.Cells(DCP_OUT + 2, 2).Resize(1, nc - 1).NumberFormat = "0"
    r.Cells(DCP_OUT + 3, 2).Resize(1, nc - 1).HorizontalAlignment = xlRight
    For i = 0 To DCP_LAYERS - 1
        r.Cells(DCP_REDEF + 2 * i, 2).Resize(1, nc - 1).NumberFormat = "0"
    Next i
    Range(r.Cells(DCP_IN, 2), r.Cells(nr, nc)).Style = "Input"
    r.Cells(DCP_IN + 1, 2).Resize(1, nc - 1).HorizontalAlignment = xlRight
    With r.Cells(DCP_IN + 2, 2).Resize(1, nc - 1)
        .NumberFormat = "yyyy-mm-dd"
        .HorizontalAlignment = xlRight
    End With

    ' Thin lines inside and thick ones around the table and its parts.
    With r.Borders
        .LineStyle = xlContinuous
        .Weight = xlThin
        .ColorIndex = xlAutomatic
    End With
    BoxTable r
    BoxTable r.Rows(1)
    BoxTable r.Columns(1)
    BoxTable Range(r.Cells(DCP_IN, 1), r.Cells(DCP_BLOWS, nc))
End Sub
Private Sub BoxTable(ByVal r As Range)
'
'   Draw a thick line around some cells.
'
    Dim edge As Variant

    For Each edge In Array(xlEdgeLeft, xlEdgeTop, xlEdgeBottom, xlEdgeRight)
        With r.Borders(edge)
            .LineStyle = xlContinuous
            .Weight = xlMedium
            .ColorIndex = xlAutomatic
        End With
    Next edge
End Sub
Private Sub ClearPage(ByVal r As Range)
'
'   Make some cells part of the page around the tables again.
'
    r.ClearContents
    r.Style = "Normal"
    r.Borders.LineStyle = xlNone
    r.Interior.Color = ActiveSheet.Cells(1, 1).Interior.Color
End Sub
Private Function ReadTest(ByVal r As Range, ByVal c As Long, Blows() As Double, Depth() As Double) As Long
'
'   Test the test in a column of the table, and read it into arrays for the
'   DLL.  Return the number of readings, or zero if there is no test in
'   the column or it is not valid.
'
'   The first reading is before any blows.  A negative number in place of
'   a reading is the DN (mm/blow) of a layer which was drilled through,
'   down to the reading after it, and the DLL is given that as a negative
'   number of blows.
'
    Dim i As Long, n As Long, last As Long, bad As Boolean
    Dim b As Double, x As Double, fake As Double

    ReadTest = 0
    last = 0
    For i = r.Rows.Count To DCP_IN Step -1
        If Not IsBlank(r.Cells(i, c)) Then
            last = i: Exit For
        End If
    Next i
    If last = 0 Then Exit Function
    bad = False
    If Not IsBlank(r.Cells(DCP_IN, c)) Then
        If Not IsNumber(r.Cells(DCP_IN, c), x) Then
            r.Cells(DCP_IN, c).Style = "Error": bad = True
        End If
    End If
    If Not IsNumber(r.Cells(DCP_BLOWS, c), b) Then b = 0
    If b <= 0 Then
        r.Cells(DCP_BLOWS, c).Style = "Error": bad = True
    End If
    ' There must be at least a reading before and after some blows.
    If last < DCP_ZERO + 1 Then last = DCP_ZERO + 1
    ReDim Blows(1 To last - DCP_ZERO + 1) As Double
    ReDim Depth(1 To last - DCP_ZERO + 1) As Double
    n = 0: fake = 0
    For i = DCP_ZERO To last
        If Not IsNumber(r.Cells(i, c), x) Then
            r.Cells(i, c).Style = "Error": bad = True
        ElseIf x < 0 Then
            ' This cannot be first or last, or follow another.
            If n = 0 Or fake > 0 Or i = last Then
                r.Cells(i, c).Style = "Error": bad = True
            Else
                fake = -x
            End If
        Else
            ' The DCP cannot go up.
            If n > 0 Then
                If x < Depth(n) Then
                    r.Cells(i, c).Style = "Error": bad = True
                End If
            End If
            n = n + 1
            Depth(n) = x
            If fake > 0 Then Blows(n) = -fake Else Blows(n) = b
            fake = 0
        End If
    Next i
    If Not bad Then
        ' The last DN is carried on down to the full depth, so the DCP
        ' cannot just stop before then.
        If Depth(n) - Depth(1) < DCP_DEPTH And Depth(n) <= Depth(n - 1) Then
            r.Cells(last, c).Style = "Error": bad = True
        End If
    End If
    If Not bad Then ReadTest = n
End Function


